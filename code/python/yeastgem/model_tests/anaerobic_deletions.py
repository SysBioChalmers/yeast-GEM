"""Anaerobic growth of deletion strains against the literature.

Reads ``data/essentialGenes/anaerobic_deletion_phenotypes.tsv``: the growth
phenotype of deletion strains in anaerobic cultures, one row per strain. The
phenotype of a strain is the best phenotype reported by any study (normal over
impaired over none), so one study in which a strain grows normally outweighs
another in which it does not; ``observations`` lists what every study reported.

The prediction is made on a model with the anaerobic condition applied and the
glucose uptake fixed at 20 mmol/gDW/h. The ratio of the growth rate of the
deletion strain to that of the wild type is classified as

* none: below 0.05,
* impaired: from 0.05 to below 0.9,
* normal: 0.9 and above.

A strain is evaluated when all its deleted genes are in the model.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

import cobra

from yeastgem.config import load_ids
from yeastgem.io import REPO_PATH

PHENOTYPES = REPO_PATH / "data" / "essentialGenes" / "anaerobic_deletion_phenotypes.tsv"

_GLC_EX_ID = "r_1714"
_GLUCOSE_UPTAKE = 20.0
_NONE_BELOW = 0.05
_NORMAL_FROM = 0.9
_RANK = {"none": 0, "impaired": 1, "normal": 2}


@dataclass(frozen=True)
class DeletionCall:
    """Measured and predicted phenotype of one strain."""

    strain: str
    genes: tuple[str, ...]
    measured: str
    predicted: str
    growth_ratio: float
    studies: tuple[str, ...]


@dataclass(frozen=True)
class AnaerobicDeletionResult:
    """Confusion matrix with a growth defect (impaired or none) as positive.

    ``calls`` holds every evaluated strain, ``skipped`` the strains with a
    gene that is not in the model.
    """

    calls: list[DeletionCall]
    skipped: list[str]
    tp: list[str]
    tn: list[str]
    fp: list[str]
    fn: list[str]

    @property
    def accuracy(self) -> float:
        total = len(self.calls)
        return (len(self.tp) + len(self.tn)) / total if total else float("nan")


def read_phenotypes(path: Path | str = PHENOTYPES) -> dict[str, dict]:
    """The phenotype of every strain, one row per strain, with the studies it comes from."""
    strains: dict[str, dict] = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="	"):
            strains[row["strain"]] = {
                "genes": tuple(row["genes"].split()),
                "phenotype": row["phenotype"],
                "studies": row["studies"].split(";"),
                "observations": row["observations"],
            }
    return strains


def best_reported(observations: str) -> str:
    """The best phenotype among the ``[normal]``, ``[impaired]`` and ``[none]`` tags of an observations cell."""
    tags = re.findall(r"\[(normal|impaired|none)\]", observations)
    return max(tags, key=_RANK.get) if tags else ""


def classify_ratio(ratio: float) -> str:
    """Phenotype class from the growth rate relative to the wild type."""
    if ratio < _NONE_BELOW:
        return "none"
    return "impaired" if ratio < _NORMAL_FROM else "normal"


def _growth(model: cobra.Model, genes: tuple[str, ...]) -> float:
    with model:
        for gene in genes:
            model.genes.get_by_id(gene).knock_out()
        value = model.slim_optimize(error_value=0.0)
    return max(float(value), 0.0)


def anaerobic_deletions(
    model_anaerobic: cobra.Model,
    *,
    phenotypes: Path | str = PHENOTYPES,
) -> AnaerobicDeletionResult:
    """Predict the growth of the deletion strains and compare with the literature.

    The model must have the anaerobic condition applied
    (``conditions.apply(model, 'anaerobic')``).
    """
    ids = load_ids()
    with model_anaerobic as model:
        model.reactions.get_by_id(_GLC_EX_ID).bounds = (-_GLUCOSE_UPTAKE, -_GLUCOSE_UPTAKE)
        model.objective = ids.biomass_rxn
        wild_type = _growth(model, ())
        if wild_type <= 0:
            raise ValueError("The wild type does not grow in the anaerobic model.")

        calls: list[DeletionCall] = []
        skipped: list[str] = []
        for strain, entry in sorted(read_phenotypes(phenotypes).items()):
            if not all(g in model.genes for g in entry["genes"]):
                skipped.append(strain)
                continue
            ratio = _growth(model, entry["genes"]) / wild_type
            calls.append(DeletionCall(strain, entry["genes"], entry["phenotype"],
                                      classify_ratio(ratio), ratio, tuple(entry["studies"])))

    tp, tn, fp, fn = [], [], [], []
    for call in calls:
        defect_measured = call.measured != "normal"
        defect_predicted = call.predicted != "normal"
        bucket = {(True, True): tp, (False, False): tn, (False, True): fp, (True, False): fn}
        bucket[(defect_measured, defect_predicted)].append(call.strain)
    return AnaerobicDeletionResult(calls, skipped, sorted(tp), sorted(tn), sorted(fp), sorted(fn))


def format_calls(result: AnaerobicDeletionResult) -> str:
    """The per-strain calls as a tab-separated table."""
    lines = ["strain\tmeasured\tpredicted\tgrowth_ratio\tstudies"]
    for call in result.calls:
        lines.append(f"{call.strain}\t{call.measured}\t{call.predicted}\t{call.growth_ratio:.3f}\t"
                     f"{' '.join(sorted(set(call.studies)))}")
    return "\n".join(lines) + "\n"
