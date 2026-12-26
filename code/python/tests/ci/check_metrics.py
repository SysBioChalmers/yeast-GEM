"""Validation metrics, compared against the target branch.

Computes growth R², the anaerobic flux fold error, the anaerobic exchange
metrics and gene-essentiality accuracy with its confusion matrix, for this
branch's model and for the target branch's model, and reports the
difference.

Comparing against the target branch rather than against committed
reference numbers matters here. ``data/testResults/README.md`` records
the values as of the last *release*, so on any curation pull request the
model has legitimately moved away from it and the comparison degenerates
into "is the tolerance wide enough". Measuring both sides in the same run
-- same code, same reference data, same solver -- isolates what this
branch actually changed.

The reference data (chemostat measurements, the deletion collection, the
anaerobic exchange rates) always comes from the current checkout: only
the model differs between the two columns.

With no ``--base-model`` the metrics are checked against the committed
table instead, which is what the release routine wants.

Run locally:
    python code/python/tests/ci/check_metrics.py
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import cobra
import matplotlib
from raven_toolbox.io import read_yaml_model

matplotlib.use("Agg")

from yeastgem import conditions, load_yeast_yaml, model_tests
from yeastgem.io import REPO_PATH
from yeastgem.model_tests.essential_genes import format_calls

_DEFAULT_RESULTS = REPO_PATH / "data" / "testResults" / "README.md"

# Tolerances are a property of the comparison, not of the model, so they
# live here rather than beside the results.
#
# Against the target branch they absorb solver noise only, since both sides
# run in the same job. Against the committed table they additionally absorb
# the reference having been produced by MATLAB with Gurobi, and a one-gene
# difference in the confusion matrix that is not solver drift: it persists
# when Python also uses Gurobi, and reflects cobrapy's single_gene_deletion
# differing from RAVEN's findGeneDeletions around the 1e-6 growth-ratio
# threshold.
_TOL_R2 = 5e-3
_TOL_ACCURACY = 5e-3
_TOL_GENE_COUNT = 2
_TOL_RELATIVE_ERROR = 1e-2
_TOL_RATIO = 5e-2
_TOL_FOLD = 5e-2

# (key, comment label, direction, tolerance)
#
# Ordered by test, not alphabetically, and written to file in this order:
# reading the file top to bottom should walk through the tests the way
# somebody would run them, rather than interleaving unrelated numbers
# because their names happen to sort together.
#
# Keys name the test they belong to. "accuracy" and "exchange_within_error"
# did not say accuracy of what, or which exchange -- readable only if you
# already knew what the file contained.
#
# "direction" says which way is an improvement, which is what makes a
# delta on a continuous metric readable: a rising R2 is a gain, a rising
# error or fold error is not. A move within tolerance still shows its
# real value -- only the icon treats it as clean, so solver noise gets a
# checkmark without hiding what actually moved.
_METRICS = [
    # Chemostat growth rates, Osterlund et al. 2013
    ("growthPredictionR2", "Growth prediction R2", "higher", _TOL_R2),

    # Intracellular fluxes under anaerobic conditions, Jouhten et al. 2008.
    #
    # One metric. The mean fold error, the fraction within 2-fold and R2
    # were all restatements of how far out the comparable predictions are,
    # so they moved together and none told you anything the median did not.
    ("anaerobicFluxMedianFoldError", "Anaerobic flux median fold error",
     "lower", _TOL_FOLD),

    # Fermentation product exchange rates, Sjoberg et al. 2024
    ("anaerobicExchangeMeanRelativeError",
     "Anaerobic exchange mean relative error", "lower", _TOL_RELATIVE_ERROR),
    ("anaerobicAmmoniumPerATPase", "Ammonium per ATPase", "none", _TOL_RATIO),

    # Single-gene deletions against the Stanford deletion collection
    ("geneEssentialityAccuracy", "Gene essentiality accuracy", "higher",
     _TOL_ACCURACY),
    ("geneEssentialityTrueNonEssential", "True non-essential genes", "higher",
     _TOL_GENE_COUNT),
    ("geneEssentialityTrueEssential", "True essential genes", "higher",
     _TOL_GENE_COUNT),
    ("geneEssentialityFalseNonEssential", "False non-essential genes", "lower",
     _TOL_GENE_COUNT),
    ("geneEssentialityFalseEssential", "False essential genes", "lower",
     _TOL_GENE_COUNT),
]

# Row labels in the committed table, mapped to the keys used here.
_ROWS = {label.lower(): key for key, label, _dir, _tol in _METRICS}


def parse_results(path: Path) -> dict[str, float]:
    """Read the metric table out of data/testResults/README.md.

    Expects rows of the form ``| Metric name | value |``. Anything else in
    the file is ignored, so the prose around the table is free to change.
    """
    found: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.match(r"^\s*\|\s*(.+?)\s*\|\s*([-\d.eE+]+)\s*\|\s*$", line)
        if not match:
            continue
        key = _ROWS.get(match.group(1).strip().lower())
        if key is not None:
            found[key] = float(match.group(2))

    missing = sorted(set(_ROWS.values()) - set(found))
    if missing:
        raise SystemExit(
            f"{path} is missing rows for: {', '.join(missing)}. "
            "The table must keep one '| name | value |' row per metric."
        )
    return found


def _findings(flux, exchange, essential) -> str:
    """The measurements behind each metric, as one markdown file.

    The counts in the QC tables link to the entries behind them; a
    validation number should be traceable the same way, rather than being
    a summary a reader has to take on trust. Sections are named after the
    metrics so a value in the comment links straight to what it summarises.

    Where a test already writes its own detail file, this points at it
    instead of copying it: growth.md holds the per-condition growth
    comparison, essentialGenes.tsv the per-gene calls.
    """
    lines = [
        "# Validation findings",
        "",
        "Generated by `check_metrics.py` on every pull request. What each",
        "number in the validation table summarises. See",
        "[README.md](README.md) for what the metrics mean.",
        "",
        "## Growth prediction R2",
        "",
        "Per-condition measured against predicted growth is in "
        "[growth.md](growth.md), regenerated at release.",
        "",
        "## Anaerobic flux median fold error",
        "",
        f"{len(flux.measurements)} measurements, of which "
        f"{flux.n_unpredicted} have no comparable ratio and are excluded "
        "from the median. Fluxes are scaled to 100 &middot; v/v_glucose. "
        "The figure and the largest errors with reaction names are in "
        "[anaerobic_flux_predictions.md](anaerobic_flux_predictions.md).",
        "",
        "| Reaction | Measured | Predicted | Fold error |",
        "|---|---:|---:|---:|",
    ]
    # Worst first: the median says the typical prediction is fine, so the
    # rows worth looking at are the ones it averages over.
    def _sort_key(row):
        try:
            return (0, -float(row[3]))
        except ValueError:
            return (-1, row[0])  # unrateable rows first
    lines += [
        "| " + " | ".join(row) + " |"
        for row in sorted(flux.measurements, key=_sort_key)
    ]

    lines += [
        "",
        "## Anaerobic exchange mean relative error",
        "",
        "| Exchange | Measured | Predicted | Relative error |",
        "|---|---:|---:|---:|",
    ]
    for _i, row in exchange.results.iterrows():
        lines.append(
            f"| {row['rxnName']} | {row['measured']:g} +/- {row['stdev']:g} "
            f"| {row['predicted']:.4f} | {row['relativeError']:+.3f} |"
        )

    lines += [
        "",
        "## Ammonium per ATPase",
        "",
        "A single ratio of two fluxes; there is nothing behind it to list.",
        "",
        "## Gene essentiality accuracy",
        "",
        f"{len(essential.tp) + len(essential.tn) + len(essential.fp) + len(essential.fn)}"
        " genes compared. The per-gene calls are in "
        "[essentialGenes.tsv](essentialGenes.tsv), and the figure and the genes "
        "that are wrong, with their names, in [essentialGenes.md](essentialGenes.md).",
        "",
        "| Call | Count |",
        "|---|---:|",
        f"| True non-essential | {len(essential.tp)} |",
        f"| True essential | {len(essential.tn)} |",
        f"| False non-essential | {len(essential.fp)} |",
        f"| False essential | {len(essential.fn)} |",
    ]
    return "\n".join(lines) + "\n"


def compute(model, findings_path: Path | None = None,
            genes_path: Path | None = None,
            figures_dir: Path | None = None) -> dict[str, float]:
    """Every validation metric for one model, keyed by test.

    ``genes_path`` receives the per-gene essentiality calls (essentialGenes.tsv).
    ``figures_dir`` receives the figures and pages of the essentiality and the
    anaerobic checks."""
    growth_r2 = model_tests.growth(model.copy())
    essential = model_tests.essential_genes(model.copy())

    anaerobic = model.copy()
    conditions.apply(anaerobic, "anaerobic")
    flux = model_tests.anaerobic_flux_predictions(anaerobic)
    exchange = model_tests.plot_anaerobic(anaerobic, plot=False)

    if genes_path is not None:
        genes_path.parent.mkdir(parents=True, exist_ok=True)
        genes_path.write_text(format_calls(essential), encoding="utf-8")
        print(f"Wrote {genes_path}")

    if findings_path is not None:
        findings_path.parent.mkdir(parents=True, exist_ok=True)
        findings_path.write_text(
            _findings(flux, exchange, essential), encoding="utf-8"
        )
        print(f"Wrote {findings_path}")

    if figures_dir is not None:
        model_tests.write_essential_genes_report(
            essential, {g.id: g.name for g in model.genes}, figures_dir
        )
        model_tests.write_anaerobic_report(
            flux, exchange, {r.id: r.name for r in model.reactions}, figures_dir
        )
        print(f"Wrote the figures and pages to {figures_dir}")

    return {
        "growthPredictionR2": float(growth_r2),
        "anaerobicFluxMedianFoldError": flux.median_fold_error,
        "anaerobicExchangeMeanRelativeError": exchange.mean_relative_error,
        "anaerobicAmmoniumPerATPase": exchange.ammonium_per_atpase,
        "geneEssentialityAccuracy": float(essential.accuracy),
        "geneEssentialityTrueNonEssential": float(len(essential.tp)),
        "geneEssentialityTrueEssential": float(len(essential.tn)),
        "geneEssentialityFalseNonEssential": float(len(essential.fp)),
        "geneEssentialityFalseEssential": float(len(essential.fn)),
    }


def _fmt_delta(change: float) -> str:
    """4 significant digits, or a bare ``0`` for an exact (non-)change.

    Tolerance decides whether a move counts as a *regression* -- it must
    not also decide whether the reader gets to see the move at all. A
    change under tolerance is still a real change; showing it as literally
    ``0`` reads as "nothing moved" when something did, just not enough to
    matter for the verdict.
    """
    return f"{change:+.4g}" if abs(change) > 1e-9 else "0"


def _verdict(value: float, base: float, direction: str, tol: float):
    """Return ``(delta_text, icon, is_regression)`` for one metric."""
    change = value - base
    delta = _fmt_delta(change)
    if abs(change) <= tol:
        return delta, ":white_check_mark:", False
    if direction == "none":
        return delta, ":warning:", False
    improved = (change > 0) if direction == "higher" else (change < 0)
    return delta, (":white_check_mark:" if improved else ":x:"), not improved


def render(current: dict, base: dict, base_ref: str, solver: str,
           run_url: str = "") -> str:
    """Render the comparison for a pull-request comment."""
    rows, regressions, moved = [], 0, 0
    for key, label, direction, tol in _METRICS:
        value = current[key]
        if key not in base:
            rows.append(f"| {label} | {value:.4g} | — | new | :grey_question: |")
            continue
        delta, icon, regression = _verdict(value, base[key], direction, tol)
        regressions += regression
        moved += delta != "0"
        rows.append(
            f"| {label} | {value:.4g} | {base[key]:.4g} | {delta} | {icon} |"
        )

    if regressions:
        verdict = (
            f":x: **{regressions} metric(s) got worse vs `{base_ref}`.** "
            "Review the :x: rows."
        )
    elif moved:
        verdict = (
            f":white_check_mark: **No regressions vs `{base_ref}`** "
            f"({moved} metric(s) moved, none for the worse)."
        )
    else:
        verdict = (
            f":white_check_mark: **Unchanged vs `{base_ref}`** — every metric "
            "is within tolerance."
        )

    lines = [
        "## Validation metrics",
        "",
        verdict,
        "",
        f"| Metric | This branch | `{base_ref}` | &Delta; | |",
        "| --- | ---: | ---: | ---: | :---: |",
        *rows,
        "",
        f"Solver: `{solver}`. Values to 4 significant digits. A change "
        "within tolerance still gets a checkmark. Direction matters: a "
        "rising R2 or accuracy is an improvement, a rising error or "
        "false-call count is not.",
        "",
        "_Both columns are computed in this run, against the same reference "
        "data — only the model differs._",
    ]
    if run_url:
        lines += ["", f"[Full workflow run]({run_url})"]
    return "\n".join(lines) + "\n"


def _select_solver() -> str:
    """Pick a solver that actually works, and say which.

    cobrapy takes whatever optlang resolves, which is Gurobi whenever
    gurobipy is importable -- including when the licence is present but
    declines to issue a session. That failure surfaces much later as an
    unreadable SBML file, because building the model is the first thing
    that needs a solver, so it reads as a corrupt model rather than a
    licence problem. Probing once here turns it into one clear line.

    optlang.available_solvers is keyed in upper case (GUROBI, GLPK), while
    cobra's Configuration().solver wants lower case. Getting that backwards
    silently skipped every candidate and reported no solver at all, which
    is worse than the problem it was added to fix -- hence the assertion
    below rather than a quiet `continue`.
    """
    import optlang
    from cobra import Configuration

    available = dict(getattr(optlang, "available_solvers", {}))
    if not available:
        raise SystemExit("::error::optlang reports no solvers at all")

    tried = []
    for name in ("GUROBI", "GLPK"):
        if not available.get(name):
            tried.append(f"{name}: not installed")
            continue
        try:
            getattr(optlang, f"{name.lower()}_interface").Model()
        except Exception as exc:  # licence declined, or a broken install
            tried.append(f"{name}: unusable ({exc})")
            print(f"::warning::{name} is installed but unusable ({exc}); "
                  "trying the next solver")
            continue
        Configuration().solver = name.lower()
        print(f"Solver: {name.lower()}")
        return name.lower()

    raise SystemExit(
        "::error::no usable LP solver. Tried " + "; ".join(tried)
        + f". optlang reports: {available}"
    )


def _load(path: Path | None):
    if path is None:
        return load_yeast_yaml()
    if path.suffix in {".yml", ".yaml"}:
        # raven_toolbox.io.read_yaml_model, not cobra.io.load_yaml_model:
        # the latter silently drops RAVEN-only fields.
        return read_yaml_model(str(path))
    return cobra.io.read_sbml_model(str(path))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=None,
                        help="model to measure (default: this checkout's)")
    parser.add_argument("--base-model", type=Path, default=None,
                        help="target-branch model; when given, the comparison "
                             "is against this instead of the committed table")
    parser.add_argument("--results", type=Path, default=_DEFAULT_RESULTS,
                        help="committed results table, used when there is no "
                             "--base-model")
    parser.add_argument("--findings", type=Path, default=None,
                        help="write the measurements behind each metric here")
    parser.add_argument("--genes", type=Path, default=None,
                        help="write the per-gene essentiality calls here "
                             "(essentialGenes.tsv)")
    parser.add_argument("--figures", type=Path, default=None,
                        help="write the figures and pages of the essentiality "
                             "and anaerobic checks into this folder")
    parser.add_argument("--emit", type=Path, default=None,
                        help="write the measured values as key<TAB>value, for "
                             "build_qc_report.py to compare and render")
    parser.add_argument("--markdown", type=Path, default=None,
                        help="write the comparison here, for a PR comment")
    parser.add_argument("--base-ref", default="the target branch")
    parser.add_argument("--run-url", default="")
    args = parser.parse_args()

    solver = _select_solver()
    model = _load(args.model)

    print("Measuring this branch ...")
    current = compute(model, args.findings, args.genes, args.figures)

    if args.emit is not None:
        args.emit.parent.mkdir(parents=True, exist_ok=True)
        args.emit.write_text(
            # In _METRICS order, not sorted: the file should read as a walk
            # through the tests, rather than interleaving unrelated numbers
            # because their names happen to sort together.
            # Rounded to 3 decimals, well below the smallest tolerance (5e-3), so
            # solver noise does not show up in the diff.
            "".join(f"{k}\t{round(current[k], 3)}\n"
                    for k, _label, _dir, _tol in _METRICS if k in current),
            encoding="utf-8",
        )
        print(f"Wrote {args.emit}")
        # Emitting is for the report, which does its own comparison against
        # the target branch. Comparing here as well would mean measuring the
        # base model twice.
        return 0

    if args.base_model is not None:
        print(f"Measuring {args.base_ref} ...")
        base = compute(_load(args.base_model))
        source = args.base_ref
    else:
        base = parse_results(args.results)
        source = str(args.results)

    width = max(len(label) for _k, label, _d, _t in _METRICS)
    regressions = []
    for key, label, direction, tol in _METRICS:
        if key not in base:
            continue
        delta, _icon, regression = _verdict(current[key], base[key], direction, tol)
        print(f"  {label:<{width}}  {current[key]:>12.6g}  vs "
              f"{base[key]:>12.6g}   {delta}")
        if regression:
            regressions.append(label)

    if args.markdown is not None:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(
            render(current, base, source, solver, args.run_url),
            encoding="utf-8",
        )
        print(f"\nWrote summary to {args.markdown}")

    if regressions:
        print(f"\nFAILED — worse than {source}: {', '.join(regressions)}")
        return 1
    print(f"\nNo regressions against {source}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
