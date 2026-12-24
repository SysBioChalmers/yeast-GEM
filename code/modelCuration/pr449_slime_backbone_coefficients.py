"""Backbone coefficients of the SLIME reactions that differ from the molar mass of the lipid.

In a SLIME reaction a lipid species splits into a backbone and chains, and the coefficient of the
backbone is the molar mass of the whole species in g/mmol (Sanchez et al. 2019, BMC Syst Biol
12:107). 150 of the 180 SLIME reactions that split one species into one backbone have a
coefficient equal to the molar mass of the formula of the species. This script sets the
coefficient of the other 30 to that molar mass, with the atomic masses that reproduce the 150
(for example H 1.00794, N 14.00674, O 15.9994, P 30.973762).

The changes are written to ``data/modelCuration/pr449_slime_backbone_coefficients/changes.tsv``. The file
``model/yeast-GEM.yml`` is edited line by line inside the block of each reaction, so that no other
line of the file changes.

Usage, from any directory::

    python code/modelCuration/pr449_slime_backbone_coefficients.py --dry-run   # table only
    python code/modelCuration/pr449_slime_backbone_coefficients.py             # validate and apply
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
MODEL = REPO / "model" / "yeast-GEM.yml"
TABLE = REPO / "data" / "modelCuration" / "pr449_slime_backbone_coefficients" / "changes.tsv"

ELEMENT_MASS = {
    "C": 12.011, "H": 1.00794, "N": 14.00674, "O": 15.9994, "P": 30.973762,
    "S": 32.066, "Fe": 55.847, "Co": 58.9332, "K": 39.0983, "Na": 22.98977,
    "Mg": 24.305, "Ca": 40.078, "Cl": 35.4527, "Cu": 63.546, "Mn": 54.93805,
    "Zn": 65.39,
}
TOLERANCE = 1e-6          # g/mmol; a coefficient within it of the molar mass is kept
DECIMALS = 9              # the coefficients of the model have up to nine decimals
COLUMNS = ("reaction", "metabolite", "species", "formula", "old", "new")
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def molar_mass(formula: str) -> float:
    counts: Counter = Counter()
    pos = 0
    for match in _TOKEN.finditer(formula):
        if match.start() != pos:
            raise ValueError(f"cannot parse formula {formula!r}")
        element, number = match.groups()
        counts[element] += int(number) if number else 1
        pos = match.end()
    if pos != len(formula):
        raise ValueError(f"cannot parse formula {formula!r}")
    return sum(ELEMENT_MASS[e] * n for e, n in counts.items()) / 1000


def blocks(lines: list[str], section: str) -> list[tuple[int, int]]:
    """First and last line (end exclusive) of each entry of a top-level list of the model."""
    start = lines.index(section)
    end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith("- ")), len(lines))
    heads = [i for i in range(start + 1, end) if lines[i].startswith("  - !!omap")]
    return [(h, heads[k + 1] if k + 1 < len(heads) else end) for k, h in enumerate(heads)]


def field(lines: list[str], block: tuple[int, int], key: str) -> str | None:
    prefix = f"    - {key}: "
    for i in range(*block):
        if lines[i].startswith(prefix):
            return lines[i][len(prefix):].strip()
    return None


def build_table(lines: list[str]) -> list[dict]:
    mets = {}
    for block in blocks(lines, "- metabolites:"):
        mets[field(lines, block, "id")] = (field(lines, block, "name"), field(lines, block, "formula"))
    rows = []
    for block in blocks(lines, "- reactions:"):
        if "      - SLIME reaction" not in lines[block[0]:block[1]]:
            continue
        entries = []
        start = next(i for i in range(*block) if lines[i] == "    - metabolites: !!omap")
        for i in range(start + 1, block[1]):
            match = re.fullmatch(r"      - (s_\d+): (-?[\d.eE+-]+)", lines[i])
            if not match:
                break
            entries.append((match.group(1), float(match.group(2)), i))
        substrates = [e for e in entries if e[1] < 0]
        backbones = [e for e in entries if e[1] > 0 and (mets[e[0]][0] or "").endswith("backbone")]
        if len(substrates) != 1 or len(backbones) != 1:
            continue
        name, formula = mets[substrates[0][0]]
        if not formula:
            continue
        new = round(molar_mass(formula), DECIMALS)
        if abs(backbones[0][1] - new) > TOLERANCE:
            rows.append(dict(reaction=field(lines, block, "id"), metabolite=backbones[0][0],
                             species=name, formula=formula, old=repr(backbones[0][1]),
                             new=f"{new:.{DECIMALS}f}".rstrip("0")))
    return rows


def validate(rows: list[dict], lines: list[str]) -> list[str]:
    errors = []
    index = {field(lines, b, "id"): b for b in blocks(lines, "- reactions:")}
    for row in rows:
        block = index.get(row["reaction"])
        if block is None:
            errors.append(f"{row['reaction']}: not in the model")
            continue
        found = [i for i in range(*block) if lines[i].startswith(f"      - {row['metabolite']}: ")]
        if len(found) != 1:
            errors.append(f"{row['reaction']}: {row['metabolite']} found {len(found)} times")
        elif float(lines[found[0]].split(": ")[1]) != float(row["old"]):
            errors.append(f"{row['reaction']}: coefficient is {lines[found[0]].split(': ')[1]}, "
                          f"the table expects {row['old']}")
        if abs(float(row["new"]) - float(row["old"])) < TOLERANCE:
            errors.append(f"{row['reaction']}: the new coefficient equals the old one")
    if len({r["reaction"] for r in rows}) != len(rows):
        errors.append("a reaction appears twice")
    return errors


def apply(rows: list[dict], lines: list[str]) -> list[str]:
    out = list(lines)
    index = {field(lines, b, "id"): b for b in blocks(lines, "- reactions:")}
    for row in rows:
        i = next(i for i in range(*index[row["reaction"]])
                 if out[i].startswith(f"      - {row['metabolite']}: "))
        out[i] = f"      - {row['metabolite']}: {row['new']}"
    return out


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dry-run", action="store_true", help="write the table and stop")
    args = parser.parse_args(argv)
    text = MODEL.read_bytes().decode("utf-8")
    newline = "\r\n" if "\r\n" in text else "\n"
    lines = text.split(newline)
    rows = build_table(lines)
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    with TABLE.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} backbone coefficients differ from the molar mass, written to "
          f"{TABLE.relative_to(REPO)}")
    errors = validate(rows, lines)
    for error in errors:
        print("error:", error)
    if errors:
        return 1
    if args.dry_run:
        return 0
    MODEL.write_bytes(newline.join(apply(rows, lines)).encode("utf-8"))
    print(f"updated {MODEL.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
