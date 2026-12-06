"""Deletion strains: measured growth phenotype against the prediction of Yeast9.1.2.

Reads data/essentialGenes/anaerobic_deletion_phenotypes.tsv (growth of deletion
strains in anaerobic cultures, one row per strain) and
results/ko_panel.tsv (anaerobic batch growth at a glucose uptake of
20 mmol/gDW/h, updated constraints). A strain is matched when its deleted genes
are the genes removed in the prediction.

* measured phenotype: the best phenotype reported by any study (normal over
  impaired over none);
* predicted phenotype: the ratio of the predicted growth rate to that of the
  wild type, below 0.05 none, from 0.05 to below 0.9 impaired, 0.9 and above
  normal. Impaired means that the strain grows, at a lower rate than the wild
  type.

Writes results/deletion_comparison.tsv, results/deletion_essentiality.tsv (Table 3), results/deletion_confusion.tsv (true and
false positives and negatives with a growth defect, impaired or none, as
positive, and with no growth as positive) and results/figures/figDeletions.{png,pdf}.
The same classification runs in the model tests
(yeastgem.model_tests.anaerobic_deletions).
Usage: python deletion_comparison.py [variant]   (default vdev_new)
"""
import csv
import os
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = STUDY.parent.parent
R = Path(os.environ.get("ANAEROBIC_RESULTS", STUDY / "results"))
VARIANT = sys.argv[1] if len(sys.argv) > 1 else "vdev_new"


def read(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


panel = {r["strain"]: r for r in read(R / "ko_panel.tsv") if r["variant"] == VARIANT}
by_genes = {frozenset(r["genes_in_model"].split()): (name, r) for name, r in panel.items() if r["genes_in_model"]}
WT = float(panel["wild type"]["mu"])


def predicted_class(ratio):
    return "none" if ratio < 0.05 else "impaired" if ratio < 0.9 else "normal"


# phenotype of each strain
measured = {frozenset(r["genes"].split()): {"phenotype": r["phenotype"], "studies": set(r["studies"].split(";")),
                                            "observations": r["observations"]}
            for r in read(REPO / "data" / "essentialGenes" / "anaerobic_deletion_phenotypes.tsv")}

rows = []
for genes, entry in measured.items():
    if genes not in by_genes:
        continue
    name, pr = by_genes[genes]
    ratio = float(pr["mu"]) / WT
    rows.append({"strain": name, "measured": entry["phenotype"], "predicted": predicted_class(ratio),
                 "growth_ratio": f"{ratio:.3f}", "reduction_pct": f"{100 * (1 - ratio):.1f}", "agree": int(entry["phenotype"] == predicted_class(ratio)),
                 "studies": " ".join(sorted(entry["studies"]))})
rows.sort(key=lambda r: r["strain"])

with open(R / "deletion_comparison.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
n = len(rows)
print(f"{sum(r['agree'] for r in rows)} of {n} strains: predicted phenotype equals the measured one")


def confusion(positive):
    tp = sum(1 for r in rows if r["measured"] in positive and r["predicted"] in positive)
    fn = sum(1 for r in rows if r["measured"] in positive and r["predicted"] not in positive)
    fp = sum(1 for r in rows if r["measured"] not in positive and r["predicted"] in positive)
    tn = sum(1 for r in rows if r["measured"] not in positive and r["predicted"] not in positive)
    return tp, fp, fn, tn


with open(R / "deletion_confusion.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["positive", "TP", "FP", "FN", "TN", "sensitivity", "specificity", "accuracy"])
    for label, positive in (("growth defect (impaired or none)", {"impaired", "none"}), ("no growth", {"none"})):
        tp, fp, fn, tn = confusion(positive)
        writer.writerow([label, tp, fp, fn, tn, f"{tp / (tp + fn):.2f}" if tp + fn else "",
                         f"{tn / (tn + fp):.2f}" if tn + fp else "", f"{(tp + tn) / n:.2f}"])
        print(f"{label}: TP {tp}, FP {fp}, FN {fn}, TN {tn}")

# Table 3: measured and predicted growth class of every strain, with one reference that reports the best phenotype;
# the references are the fewest studies that cover all strains
REFERENCES = {"Ansell1997": "Ansell et al. 1997", "Arikawa1998": "Arikawa et al. 1998", "Bakker2000": "Bakker et al. 2000",
              "Boles1998": "Boles et al. 1998", "Camarasa2003": "Camarasa et al. 2003", "SaintPrix2004": "Saint-Prix et al. 2004"}
CLASS_NAMES = {"normal": "not essential", "impaired": "impaired", "none": "essential"}


def reference(entry):
    """First study of REFERENCES that reports the best phenotype of the strain."""
    reporting = {m.group(1) for m in re.finditer(r"(\w+) \[" + entry["phenotype"] + r"\]", entry["observations"])}
    for study in REFERENCES:
        if study in reporting:
            return REFERENCES[study]
    raise ValueError(f"no listed study reports {entry['phenotype']}: {sorted(reporting)}")


table = []
for genes, entry in measured.items():
    if genes in by_genes:
        name, pr = by_genes[genes]
        table.append({"strain": name, "experiment": CLASS_NAMES[entry["phenotype"]],
                      "predicted": CLASS_NAMES[predicted_class(float(pr["mu"]) / WT)], "reference": reference(entry)})
table.sort(key=lambda t: (len(t["strain"].split()), t["strain"]))
with open(R / "deletion_essentiality.tsv", "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(table[0]), delimiter="	")
    writer.writeheader()
    writer.writerows(table)

# figure: one row per strain
cmap = {"normal": "#1bae7a", "impaired": "#eda100", "none": "#d6403f"}
marker = {"normal": "s", "impaired": "D", "none": "X"}   # the shape repeats the class, for readers who do not distinguish the colours
# growth rate relative to the wild type: the classes of predicted_class
LABELS = {"normal": "normal", "impaired": "impaired", "none": "no growth"}
fig, ax = plt.subplots(figsize=(4.4, 4.7))
for i, r in enumerate(rows):
    y = n - i
    ax.scatter(0, y, marker=marker[r["measured"]], s=90, color=cmap[r["measured"]])
    ax.scatter(1, y, marker=marker[r["predicted"]], s=90, color=cmap[r["predicted"]])
ax.set_yticks([n - i for i in range(n)])
ax.set_yticklabels([r["strain"] for r in rows], fontsize=8)
ax.set_xticks([0, 1]); ax.set_xticklabels(["measured", "predicted"], fontsize=9)
ax.set_xlim(-0.5, 1.5)
ax.legend(handles=[plt.Line2D([], [], marker=marker[k], ls="", color=cmap[k], label=label) for k, label in LABELS.items()],
          fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=1)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
(R / "figures").mkdir(parents=True, exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(R / "figures" / f"figDeletions.{ext}", dpi=300)
print("written", R / "figures" / "figDeletions.png")
