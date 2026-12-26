"""Reaction direction notes and the ergosterol and lanosterol ester synthesis reactions.

Two changes to ``model/yeast-GEM.yml``:

* ``r_0127`` and ``r_0129`` (oleoyl-CoA:ergosterol and oleoyl-CoA:lanosterol acyltransferase)
  become reversible, as the other eight sterol acyltransferase reactions (``r_0126``,
  ``r_0128``, ``r_0130`` to ``r_0135``) are. Their computed standard free energy change is
  -3.61 kcal/mol, the same as that of the reactions that are reversible. Their note is replaced
  by one that records the earlier direction.
* The note "rxnDirection curated (PR #227)" on the other 20 reactions cites the pull request
  that changed their direction as #227, which is an issue about authorship. The pull request
  is #228.

The changes are written to ``data/modelCuration/pr448_ergosterol_ester_direction/changes.tsv``. The
file ``model/yeast-GEM.yml`` is edited line by line inside the block of each reaction, so that
no other line of the file changes.

Usage, from any directory::

    python code/modelCuration/pr448_ergosterol_ester_direction.py --dry-run   # table only
    python code/modelCuration/pr448_ergosterol_ester_direction.py             # validate and apply
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
MODEL = REPO / "model" / "yeast-GEM.yml"
TABLE = REPO / "data" / "modelCuration" / "pr448_ergosterol_ester_direction" / "changes.tsv"

OLD_NOTE = "rxnDirection curated (PR #227)"
NEW_NOTE = "rxnDirection curated (PR #228)"
REVERTED_NOTE = ("reversible; the irreversible direction set in PR #228 is reverted, the computed "
                 "standard free energy change is -3.61 kcal/mol")
REVERSIBLE = ("r_0127", "r_0129")
COLUMNS = ("reaction", "field", "old", "new")


def reaction_blocks(lines: list[str]) -> dict[str, tuple[int, int]]:
    """Map each reaction id to the first and last line (end exclusive) of its block."""
    start = next(i for i, line in enumerate(lines) if line == "- reactions:")
    heads = [i for i in range(start, len(lines)) if lines[i].startswith("  - !!omap")]
    end_of_section = next((i for i in range(start + 1, len(lines))
                           if lines[i].startswith("- ")), len(lines))
    blocks = {}
    for k, head in enumerate(heads):
        stop = heads[k + 1] if k + 1 < len(heads) else end_of_section
        rid = lines[head + 1].strip()
        assert rid.startswith("- id: "), rid
        blocks[rid[len("- id: "):]] = (head, stop)
    return blocks


def field_line(lines: list[str], block: tuple[int, int], key: str) -> int | None:
    for i in range(*block):
        if lines[i].startswith(f"    - {key}:"):
            return i
    return None


def read_note(line: str) -> str:
    return line.split(":", 1)[1].strip().strip('"')


def build_table(lines: list[str]) -> list[dict]:
    blocks = reaction_blocks(lines)
    rows = []
    for rid, block in blocks.items():
        i = field_line(lines, block, "notes")
        if i is None or OLD_NOTE not in read_note(lines[i]):
            continue
        note = read_note(lines[i])
        if rid in REVERSIBLE:
            j = field_line(lines, block, "lower_bound")
            rows.append(dict(reaction=rid, field="lower_bound",
                             old=lines[j].split(":", 1)[1].strip(), new="-1000.0"))
            rows.append(dict(reaction=rid, field="notes", old=note,
                             new=note.replace(OLD_NOTE, REVERTED_NOTE)))
        else:
            rows.append(dict(reaction=rid, field="notes", old=note,
                             new=note.replace(OLD_NOTE, NEW_NOTE)))
    return rows


def validate(rows: list[dict], lines: list[str]) -> list[str]:
    errors = []
    blocks = reaction_blocks(lines)
    for row in rows:
        rid = row["reaction"]
        if rid not in blocks:
            errors.append(f"{rid}: not in the model")
            continue
        i = field_line(lines, blocks[rid], row["field"])
        if i is None:
            errors.append(f"{rid}: no field {row['field']}")
            continue
        current = lines[i].split(":", 1)[1].strip().strip('"')
        if current != row["old"]:
            errors.append(f"{rid}.{row['field']}: is {current!r}, the table expects {row['old']!r}")
        if row["field"] == "lower_bound" and row["new"] != "-1000.0":
            errors.append(f"{rid}: lower bound {row['new']} is not -1000.0")
    reversible = {r["reaction"] for r in rows if r["field"] == "lower_bound"}
    if reversible != set(REVERSIBLE):
        errors.append(f"reactions made reversible are {sorted(reversible)}, expected {list(REVERSIBLE)}")
    noted = [r for r in rows if r["field"] == "notes"]
    if len(noted) != 22:
        errors.append(f"{len(noted)} reactions have the note, expected 22")
    if len({r["reaction"] for r in noted}) != len(noted):
        errors.append("a reaction has two note changes")
    return errors


def apply(rows: list[dict], lines: list[str]) -> list[str]:
    blocks = reaction_blocks(lines)
    out = list(lines)
    for row in rows:
        i = field_line(out, blocks[row["reaction"]], row["field"])
        key = row["field"]
        value = row["new"] if key == "lower_bound" else f'"{row["new"]}"'
        out[i] = f"    - {key}: {value}"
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
    changed = len({r["reaction"] for r in rows})
    print(f"{len(rows)} changes in {changed} reactions, written to {TABLE.relative_to(REPO)}")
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
