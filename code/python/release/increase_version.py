"""Python port of ``code/increaseVersion.m``, run on a ``release/X.Y.Z``
branch in CI.

Builds the whole release: bump validation, naming the release in
``history.md``, stamping the version, running the model tests, refreshing
every text artifact those tests feed -- ``README.md``,
``data/testResults/README.md``, ``data/testResults/growth.md`` +
``growth.png``, ``data/testResults/essentialGenes.tsv`` -- and writing
``model/yeast-GEM.xml``, ``.txt``, ``.xlsx`` and ``.mat`` and
``model/dependencies.txt`` with ``save_yeast_yaml``
(``raven_toolbox.io.export_for_git``).

``_stamp_yaml`` below edits the text of ``model/yeast-GEM.yml`` rather
than loading the model and rewriting it whole: a full rewrite would touch
every line's formatting incidentally, while a release commit should only
ever change the three metadata lines it is actually stamping. The model is
loaded after stamping, so the exported files carry the release's id,
version and date. See ``.github/workflows/release.yml``.

Two subcommands:

``validate``
    Check that ``--version`` is a legal bump from ``version.txt`` and
    that ``history.md`` has entries for it: under a ``### yeast X.Y.Z:``
    heading, or under the ``### Unreleased:`` heading that pull requests
    add their lines to. No side effects; run before the release branch is
    cut, so a bad version number fails before anything is written.

``build``
    Run on the release branch. Renames the ``### Unreleased:`` heading of
    ``history.md`` to ``### yeast X.Y.Z:``, stamps ``model/yeast-GEM.yml``,
    runs the tests, refreshes every file above, writes the model files, and
    guards that nothing else changed.

Run locally:
    python code/python/release/increase_version.py validate --version 9.1.1
    python code/python/release/increase_version.py build --version 9.1.1
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from datetime import UTC, datetime

import cobra
import matplotlib

matplotlib.use("Agg")

from yeastgem import conditions, load_yeast_yaml, model_tests, save_yeast_yaml
from yeastgem.io import REPO_PATH

# The model files of a release, all written by raven-toolbox.
_RELEASE_FORMATS = ("xml", "txt", "xlsx", "mat")

_VERSION_TXT = REPO_PATH / "version.txt"
_HISTORY_MD = REPO_PATH / "history.md"
_YEAST_YML = REPO_PATH / "model" / "yeast-GEM.yml"
_ROOT_README = REPO_PATH / "README.md"
_RESULTS_README = REPO_PATH / "data" / "testResults" / "README.md"

# Matches root README.md's whole "# Model overview" section, from the
# heading up to (not including) the next top-level heading. On develop
# this is a static placeholder -- see the section itself -- so unlike
# the row-only rewrite this used to be, a release has to build the
# section from scratch rather than edit an existing table in place.
_MODEL_OVERVIEW_RE = re.compile(r"^# Model overview\n.*?(?=^# )", re.M | re.S)

# Tracked files this step is allowed to change. Anything else in the working
# tree after it runs means develop and this branch have diverged in a way
# that was not accounted for -- mirrors the git diff --numstat guard at the
# end of increaseVersion.m. model/yeast-GEM.xml/.txt/.xlsx/.mat and
# version.txt are not tracked on develop, so git diff does not list them.
_EXPECTED_CHANGED = {
    "version.txt",
    "model/yeast-GEM.yml",
    "model/dependencies.txt",
    "history.md",
    "README.md",
    "data/testResults/README.md",
    "data/testResults/growth.md",
    "data/testResults/growth.png",
    "data/testResults/essentialGenes.tsv",
    "data/testResults/essentialGenes.md",
    "data/testResults/essentialGenes.png",
    "data/testResults/anaerobic_flux_predictions.md",
    "data/testResults/anaerobic_flux_predictions.png",
    "data/testResults/anaerobic_products.png",
}


def _parse_version(text: str) -> tuple[int, int, int]:
    parts = text.strip().split(".")
    if len(parts) != 3 or not all(p.isdigit() for p in parts):
        raise SystemExit(f"'{text}' is not a X.Y.Z version")
    return tuple(int(p) for p in parts)  # type: ignore[return-value]


def _is_legal_bump(old: tuple[int, int, int], new: tuple[int, int, int]) -> bool:
    major, minor, patch = old
    return new in {
        (major + 1, 0, 0),
        (major, minor + 1, 0),
        (major, minor, patch + 1),
    }


# The heading that pull requests add their history.md lines under. A
# release renames it to the release heading; the next pull request adds a
# new one above that.
_UNRELEASED_RE = re.compile(r"^### Unreleased:?[ \t]*$", re.M)


def _release_heading(version: str) -> str:
    return f"### yeast {version}:"


def _section_body(text: str, heading: re.Match) -> str:
    """The lines between a heading and the next ``###`` heading."""
    rest = text[heading.end():]
    following = re.search(r"^### ", rest, re.M)
    return rest[:following.start()] if following else rest


def _check_history(text: str, version: str) -> None:
    """Fail unless history.md has entries for ``version``.

    They are under the release heading, written by hand, or under the
    Unreleased heading, which the build renames. Both at once is refused:
    the entries would end up under two headings for one release.
    """
    released = re.search(rf"^{re.escape(_release_heading(version))}[ \t]*$",
                         text, re.M)
    unreleased = _UNRELEASED_RE.search(text)
    pending = unreleased is not None and _section_body(text, unreleased).strip()
    if released and pending:
        raise SystemExit(
            f"history.md has both a '{_release_heading(version)}' heading and "
            "entries under '### Unreleased:'. Move the entries under one of "
            "the two headings before cutting the release branch."
        )
    if not released and not pending:
        raise SystemExit(
            f"history.md has no entries for {version}: add them under "
            "'### Unreleased:' (or a "
            f"'{_release_heading(version)}' heading) before cutting the "
            "release branch."
        )


def _name_release(text: str, version: str) -> str:
    """Rename the Unreleased heading of history.md to the release heading.

    Unchanged if there is no Unreleased heading, which is the case when
    the release heading was written by hand.
    """
    return _UNRELEASED_RE.sub(_release_heading(version), text, count=1)


def _current_version_text() -> str:
    """The currently-released version.

    version.txt lives on main only (develop does not track it -- see
    branch-hygiene.yml), but validate runs from a develop checkout when
    cutting a release. Read the local file if this happens to be run on
    a checkout that has one (main, or an already-cut release branch);
    otherwise fetch it from origin/main.
    """
    if _VERSION_TXT.is_file():
        return _VERSION_TXT.read_text(encoding="utf-8")
    subprocess.run(
        ["git", "fetch", "--depth=1", "origin", "main"], cwd=REPO_PATH,
        capture_output=True, text=True, check=True,
    )
    result = subprocess.run(
        ["git", "show", "origin/main:version.txt"], cwd=REPO_PATH,
        capture_output=True, text=True, check=True,
    )
    return result.stdout


def cmd_validate(args: argparse.Namespace) -> int:
    old = _parse_version(_current_version_text())
    new = _parse_version(args.version)
    if not _is_legal_bump(old, new):
        raise SystemExit(
            f"{args.version} is not a legal bump from "
            f"{'.'.join(map(str, old))} (must be exactly one major, minor "
            "or patch step)"
        )

    _check_history(_HISTORY_MD.read_text(encoding="utf-8"), args.version)

    print(f"{args.version} is a legal bump from "
          f"{'.'.join(map(str, old))}, and history.md is ready.")
    return 0


def _stamp_yaml(version: str) -> None:
    """Rewrite the three metadata lines RAVEN's exportForGit reads.

    Everything else in the file -- every reaction, metabolite, gene --
    is untouched text, so this cannot introduce the kind of diff a full
    model rewrite would.

    The version line is a special case, handled separately below: RAVEN's
    writeYAMLmodel.m (writeMetadata) omits it entirely whenever
    model.version is empty, which is the normal state on develop -- so a
    release branch cut straight from develop, or from any commit since
    the last ordinary save, has no such line to match on. Confirmed
    directly: round-tripping the current develop yml through
    readYAMLmodel/writeYAMLmodel with no other change already drops a
    previously-committed `- version: ""` line. When that's the case,
    insert the line fresh right after `- name:`, matching writeMetadata's
    own field order (id, name, version, date).
    """
    text = _YEAST_YML.read_text(encoding="utf-8")
    today = datetime.now(UTC).strftime("%Y-%m-%d")
    substitutions = {
        r'^  - id: .*$': f'  - id: yeastGEM_v{version}',
        r'^  - date: ".*"$': f'  - date: "{today}"',
    }
    for pattern, replacement in substitutions.items():
        text, count = re.subn(pattern, replacement, text, count=1, flags=re.M)
        if count != 1:
            raise SystemExit(
                f"expected exactly one match for {pattern!r} in "
                f"{_YEAST_YML}, found {count}"
            )

    version_line = f'  - version: "{version}"'
    text, count = re.subn(r'^  - version: ".*"$', version_line, text, count=1, flags=re.M)
    if count == 0:
        text, count = re.subn(
            r'^(  - name: .*)$', rf'\1\n{version_line}', text, count=1, flags=re.M
        )
        if count != 1:
            raise SystemExit(
                f"expected exactly one '  - name: ...' line to insert the version "
                f"line after in {_YEAST_YML}, found {count}"
            )

    _YEAST_YML.write_text(text, encoding="utf-8")


def _populate_root_readme_overview(version: str, n_rxns: int, n_mets: int,
                                    n_genes: int, accuracy, tp, tn, fp, fn,
                                    r2) -> None:
    """Replace root README.md's "# Model overview" placeholder with the
    full, stamped section: main is a specific released version, so
    unlike develop these numbers do not go stale between curations.
    """
    date = datetime.now(UTC).strftime("%d-%b-%Y")
    block = f"""# Model overview

| Taxonomy | Latest update | Version | Reactions | Metabolites | Genes |
|:-------|:--------------|:------|:------|:----------|:-----|
| _Saccharomyces cerevisiae_ | {date} | {version} | {n_rxns} | {n_mets} | {n_genes} |

Validated against experimental data on every pull request; see
[data/testResults/README.md](data/testResults/README.md) for the full
methodology and additional metrics, including anaerobic flux and
fermentation-product predictions.

### Gene essentiality prediction

Predicted gene essentiality vs. the Stanford yeast deletion collection
(1107 genes):

- Accuracy: {accuracy:.3f}
- True non-essential genes: {len(tp)}
- True essential genes: {len(tn)}
- False non-essential genes: {len(fp)}
- False essential genes: {len(fn)}

### Growth prediction

Predicted vs. measured growth rate across chemostat conditions from
[Österlund _et al._ (2013)](https://doi.org/10.1186/1752-0509-7-36):

- Correlation coefficient R<sup>2</sup>: {r2:.3f}

![Growth curve](data/testResults/growth.png)

"""
    text = _ROOT_README.read_text(encoding="utf-8")
    new_text, count = _MODEL_OVERVIEW_RE.subn(block, text, count=1)
    if count != 1:
        raise SystemExit(
            "expected exactly one '# Model overview' section in "
            f"{_ROOT_README}, found {count}"
        )
    _ROOT_README.write_text(new_text, encoding="utf-8")


def _update_results_readme(version: str, r2, flux, exchange, accuracy, tp,
                            tn, fp, fn) -> None:
    """Section 2 of data/testResults/README.md: the release summary table.

    Every row is rewritten in place by label, matching
    check_metrics.py's ``_METRICS`` labels exactly, so the two never
    silently disagree about what a row is called.
    """

    solver = f"Python {sys.version.split()[0]}, cobrapy {cobra.__version__}"
    text = _RESULTS_README.read_text(encoding="utf-8")

    metadata = [
        (r"^(- Model version: )[^\n]*$", rf"\g<1>{version}"),
        (r"^(- Software: )[^\n]*$", rf"\g<1>{solver}"),
    ]
    values = [
        ("Growth prediction R2", f"{r2:.16g}"),
        ("Anaerobic flux median fold error", f"{flux.median_fold_error:.16g}"),
        ("Anaerobic exchange mean relative error",
         f"{exchange.mean_relative_error:.16g}"),
        ("Ammonium per ATPase", f"{exchange.ammonium_per_atpase:.16g}"),
        ("Gene essentiality accuracy", f"{accuracy:.16g}"),
        ("True non-essential genes", str(len(tp))),
        ("True essential genes", str(len(tn))),
        ("False non-essential genes", str(len(fp))),
        ("False essential genes", str(len(fn))),
    ]
    for pattern, replacement in metadata:
        text, count = re.subn(pattern, replacement, text, count=1, flags=re.M)
        if count != 1:
            raise SystemExit(f"expected one match for {pattern!r}, found {count}")
    for label, value in values:
        pattern = rf"^(\| {re.escape(label)} \| )[\d.eE+-]+ \|$"
        text, count = re.subn(pattern, rf"\g<1>{value} |", text, count=1,
                               flags=re.M)
        if count != 1:
            raise SystemExit(
                f"expected one match for row {label!r}, found {count}. "
                "The label here and in check_metrics.py's _METRICS must "
                "agree."
            )

    # The per-product exchange table: the whole row is rewritten, not
    # just the number, so the row and the prediction cannot fall out of
    # step -- mirrors increaseVersion.m.
    for _i, row in exchange.results.iterrows():
        label = re.sub(r" (exchange|pseudoreaction)$", "", row["rxnName"])
        within = "yes" if row["withinError"] else "no"
        pattern = rf"^\| {re.escape(label)} \|[^\n]*$"
        replacement = (
            f"| {label} | {row['measured']:g} +/- {row['stdev']:g} | "
            f"{row['predicted']:.4f} | {within} |"
        )
        text, count = re.subn(pattern, replacement, text, count=1, flags=re.M)
        if count != 1:
            raise SystemExit(
                f"expected one match for the '{label}' exchange row, "
                f"found {count}"
            )
    _RESULTS_README.write_text(text, encoding="utf-8")


def _check_only_expected_changed() -> None:
    result = subprocess.run(
        ["git", "diff", "--numstat"], cwd=REPO_PATH,
        capture_output=True, text=True, check=True,
    )
    unexpected = []
    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) != 3:
            continue
        path = parts[2].replace("\\", "/")
        if path not in _EXPECTED_CHANGED:
            unexpected.append(path)
    if unexpected:
        raise SystemExit(
            "Unexpected files changed: " + ", ".join(unexpected) + ". "
            "This usually means develop moved after the release branch "
            "was cut. Update develop, re-cut the branch, and try again."
        )
    print(f"Only expected files changed: {', '.join(sorted(_EXPECTED_CHANGED))}")


def cmd_build(args: argparse.Namespace) -> int:
    print("Naming the release in history.md")
    history = _HISTORY_MD.read_text(encoding="utf-8")
    _check_history(history, args.version)
    _HISTORY_MD.write_text(_name_release(history, args.version), encoding="utf-8")

    print("Stamping model/yeast-GEM.yml")
    _stamp_yaml(args.version)

    # Loaded after stamping, so that the model files written below carry the
    # id, version and date of the release.
    print("Loading model")
    model = load_yeast_yaml()
    model.id = f"yeastGEM_v{args.version}"

    print("Running gene essentiality analysis")
    essential = model_tests.essential_genes(model.copy(), write_output=True)

    print("Running growth analysis")
    r2 = model_tests.growth(model.copy(), write_output=True)

    print("Running anaerobic flux analysis")
    anaerobic = model.copy()
    conditions.apply(anaerobic, "anaerobic")
    flux = model_tests.anaerobic_flux_predictions(anaerobic)

    print("Running anaerobic exchange rate analysis")
    exchange = model_tests.plot_anaerobic(anaerobic, plot=False)

    print("Writing the figures and pages of the validation results")
    model_tests.write_essential_genes_report(
        essential, {g.id: g.name for g in model.genes}
    )
    model_tests.write_anaerobic_report(
        flux, exchange, {r.id: r.name for r in model.reactions}
    )

    print("Updating README.md")
    _populate_root_readme_overview(
        args.version, len(model.reactions), len(model.metabolites),
        len(model.genes), essential.accuracy, essential.tp, essential.tn,
        essential.fp, essential.fn, r2,
    )

    print("Updating data/testResults/README.md")
    _update_results_readme(
        args.version, r2, flux, exchange, essential.accuracy, essential.tp,
        essential.tn, essential.fp, essential.fn,
    )

    # Applies the canonical medium and SBO terms, checks aerobic and
    # anaerobic growth (failing the release if either fails), and writes
    # model/dependencies.txt with the four files.
    print("Writing model/yeast-GEM.xml, .txt, .xlsx and .mat")
    # save_yeast_yaml also rewrites model/yeast-GEM.yml from the model, with
    # a different quoting than the stamped file has; the stamped file is the
    # one that the release commits.
    stamped_yml = _YEAST_YML.read_bytes()
    save_yeast_yaml(model, formats=_RELEASE_FORMATS, allow_no_growth=False)
    _YEAST_YML.write_bytes(stamped_yml)

    _check_only_expected_changed()

    print(f"Bumping version.txt to {args.version}")
    _VERSION_TXT.write_text(args.version, encoding="utf-8")

    print(f"\nBuild complete for {args.version}. Remaining before this can "
          "be released: a memote snapshot.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("validate", help="check the version bump and history.md")
    p.add_argument("--version", required=True)
    p.set_defaults(func=cmd_validate)

    p = sub.add_parser("build", help="stamp, test, and refresh the release files")
    p.add_argument("--version", required=True)
    p.set_defaults(func=cmd_build)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
