"""Tables of the reactions and metabolites that were removed since release 8.0.0.

Writes ``data/deprecatedIdentifiers/deprecatedReactions.tsv`` and
``deprecatedMetabolites.tsv``. The identifiers, names and last releases are read from the SBML
file of each release tag, so the script needs a clone with all tags. An identifier is retired
when a release since 8.0.0 holds it and ``model/yeast-GEM.yml`` does not.

``REASONS`` gives the reason and the replacement of each reaction. They are taken from the
curation scripts of the releases (``v8_6_1.m``, ``v9_0_0.m``, ``v9_0_2.m`` and ``v9_1_0.m``),
from ``changerxnDirection.m`` and from ``history.md``. A metabolite that occurred only in retired
reactions names these reactions.

Usage, from any directory::

    python code/modelCuration/pr459_retired_identifiers.py --dry-run   # print the tables
    python code/modelCuration/pr459_retired_identifiers.py             # write the tables
"""

from __future__ import annotations

import argparse
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FOLDER = REPO / "data" / "deprecatedIdentifiers"
FIRST = "v8.0.0"

PROTEIN = "Protein modification, outside the scope of a metabolic model"
GENERIC = "Generic reaction, not connected to the rest of the network"
VALINE = "Duplicate in the cytoplasm of the mitochondrial reaction"
# (reactions, replacement, reason)
REASONS = [
    (("r_0559",), "r_0560", "Cytoplasmic reaction; ERG13 is only mitochondrial"),
    (("r_0887",), "", "No evidence for this side reaction of PFK1 in yeast"),
    (("r_1760",), "r_1148", "Duplicate reaction"),
    (("r_2070", "r_2071"), "r_4781;r_4782", "Replaced by the reactions of thiazole synthase"),
    (("r_4173", "r_4246", "r_4252", "r_4308"), "", GENERIC),
    (("r_4193", "r_4759"), "", "Outside the scope of a metabolic model"),
    (
        ("r_4199", "r_4200", "r_4201", "r_4207", "r_4215"),
        "",
        "Unspecific glutathione S-transferase reaction",
    ),
    (
        ("r_4225",),
        "",
        "Generic sterol transport; its genes have no proven sterol transport activity",
    ),
    (("r_4229",), "", "Generic reaction"),
    (
        (
            "r_4233",
            "r_4239",
            "r_4240",
            "r_4256",
            "r_4258",
            "r_4278",
            "r_4280",
            "r_4281",
            "r_4324",
            "r_4340",
        ),
        "",
        PROTEIN,
    ),
    (("r_4235",), "r_0534", "Duplicate reaction"),
    (
        ("r_4251",),
        "r_2441;r_2442;r_2443;r_2444;r_2445",
        "Generic reaction, replaced by the specific reactions of YGR046W",
    ),
    (
        ("r_4264",),
        "",
        "NADH-linked fumarate reduction by Osm1 is not supported; "
        "Osm1 and Frd1 reduce fumarate with FADH2 or FMNH2 (r_0454, r_0455, r_1000)",
    ),
    (("r_4265",), "r_0807", "Generic reaction, replaced by the specific reaction of YJR069C"),
    (
        ("r_4277",),
        "r_2333;r_2335;r_2337",
        "Generic reaction, replaced by the specific reactions of YPR139C",
    ),
    (("r_4323",), "", "Less precise half-reaction of r_4324, which is also retired"),
    (("r_4325",), "", "Scaffolding of iron-sulphur cluster synthesis, not a metabolic process"),
    (("r_4566",), "r_4232", "Duplicate in the reverse direction"),
    (("r_4568",), "", "Unbalanced dead-end reaction without a gene or a known mechanism"),
    (("r_4576",), "r_0096", "Half-reaction in the cytoplasm of the mitochondrial reaction"),
    (("r_4577",), "r_0352", VALINE),
    (("r_4578", "r_4580"), "r_0096", VALINE),
    (("r_4579",), "r_0097", VALINE),
    (("r_4704", "r_4706", "r_4709"), "", "Reaction of the unspecific metabolite alkanesulfonate"),
]
ISA = (
    "Reaction of a lumped lipid species; "
    "SLIME reactions replace the ISA reactions since release 8.1.0"
)
# Metabolites whose reactions are still in the model, with another metabolite in their place.
REPLACED = {
    "s_0535": (
        "",
        "Component of the lipid pseudoreaction, "
        "which uses the lipid backbones and chains of the SLIME reactions since release 8.1.0",
    ),
    "s_3824": ("s_4210", "In the membrane of the endoplasmic reticulum in later releases"),
    "s_3825": ("s_4209", "In the membrane of the endoplasmic reticulum in later releases"),
    "s_2886": ("s_4334", "The intermediate of beta-oxidation is trans-but-2-enoyl-CoA"),
}


def git(*args: str) -> bytes:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, check=True).stdout


def local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def decode(text: str) -> str:
    """The identifier without the ``__NN__`` escapes of SBML."""
    return re.sub(r"__(\d+)__", lambda m: chr(int(m[1])), text)


def read_release(tag: str) -> tuple[dict, dict]:
    """``{identifier: name}`` of the metabolites, and ``{identifier: (name, metabolites)}`` of the
    reactions of a release."""
    files = git("ls-tree", "-r", "--name-only", tag).decode().split("\n")
    path = next(f for f in files if f in ("model/yeast-GEM.xml", "ModelFiles/xml/yeastGEM.xml"))
    mets, rxns = {}, {}
    for element in ET.fromstring(git("show", f"{tag}:{path}")).iter():
        if local(element.tag) == "species":
            name = re.sub(r" \[[^\[\]]*\]$", "", element.get("name"))
            mets[re.search(r"s_\d{4}", decode(element.get("id")))[0]] = (
                f"{name} [{element.get('compartment')}]"
            )
        elif local(element.tag) == "reaction":
            used = {
                re.search(r"s_\d{4}", decode(e.get("species")))[0]
                for e in element.iter()
                if local(e.tag) == "speciesReference"
            }
            rxns[re.search(r"r_\d{4}", element.get("id"))[0]] = (element.get("name"), used)
    return mets, rxns


def build() -> tuple[list, list]:
    tags = git("tag", "--sort=v:refname").decode().split()
    tags = tags[tags.index(FIRST) :]
    present = set(
        re.findall(
            r"- id: \"?([rs]_\d{4})\b",
            (REPO / "model" / "yeast-GEM.yml").read_text(encoding="utf-8"),
        )
    )
    mets, rxns = {}, {}
    for tag in tags:
        tag_mets, tag_rxns = read_release(tag)
        mets.update({i: (tag[1:], name) for i, name in tag_mets.items() if i not in present})
        rxns.update({i: (tag[1:], *value) for i, value in tag_rxns.items() if i not in present})

    reasons = {i: (new, why) for ids, new, why in REASONS for i in ids}
    rxn_rows, met_rows = [], []
    for i, (last, name, _) in sorted(rxns.items()):
        if last == "8.0.2":
            reasons.setdefault(i, ("", ISA))
        new, why = reasons.pop(i)
        rxn_rows.append((i, new, f"{name}. Last in {last}. {why}"))
    for i, (last, name) in sorted(mets.items()):
        if i in REPLACED:
            new, why = REPLACED[i]
        else:
            users = sorted(r for r, value in rxns.items() if i in value[2])
            shown = ", ".join(users[:3]) + (f" and {len(users) - 3} more" if len(users) > 3 else "")
            new, why = "", f"Only in retired reactions ({shown})"
            if not users:
                raise SystemExit(f"{i} ({name}) needs an entry in REPLACED")
        met_rows.append((i, new, f"{name}. Last in {last}. {why}"))

    if reasons:
        raise SystemExit(f"REASONS names reactions that are not retired: {sorted(reasons)}")
    unknown = {n for _, new, _ in rxn_rows + met_rows for n in new.split(";") if n} - present
    if unknown:
        raise SystemExit(f"replacements that are not in the model: {sorted(unknown)}")
    return rxn_rows, met_rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--dry-run", action="store_true", help="print the tables without writing them"
    )
    dry_run = parser.parse_args().dry_run
    for name, rows in zip(
        ("deprecatedReactions.tsv", "deprecatedMetabolites.tsv"), build(), strict=True
    ):
        text = "".join("\t".join(row) + "\n" for row in [("id", "replaced_by", "note"), *rows])
        if dry_run:
            print(f"{name}: {len(rows)} rows\n{text}")
        else:
            (FOLDER / name).write_text(text, encoding="utf-8", newline="\n")
            print(f"{name}: {len(rows)} rows written")


if __name__ == "__main__":
    main()
