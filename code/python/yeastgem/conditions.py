"""Environments (media, oxygen, nitrogen source, ...) for yeast-GEM.

Each environment is a file ``data/conditions/<name>.yml``. The MATLAB
``applyYeastCondition`` reads the same files and applies them with RAVEN's
``applyCondition``; :func:`apply` applies them with
:func:`raven_toolbox.conditions.apply_condition`, which has the same steps in
the same order, so both languages give identical models. The steps and the
keys of the file are described in ``raven_toolbox.conditions.apply``:
``prelude.reset_exchanges``, ``cofactor_pseudoreaction``,
``biomass_stoichiometry_delta``, ``bounds`` and ``expected_uptake_count``.

The amino acid composition of the protein pseudoreaction is not part of an
environment. :func:`change_amino_acid_ratio` sets the aerobic or anaerobic
composition of Bjorkeroth et al. (2020), as the MATLAB
``changeAminoAcidRatio``.
"""
from __future__ import annotations

import csv
import functools
import re
import warnings
from pathlib import Path
from typing import Any

import cobra
import yaml
from raven_toolbox.conditions import apply_condition
from raven_toolbox.conditions import load_condition as _load_condition_file

from yeastgem.paths import find_repo_root

_PROTEIN_MET_NAME = "protein"  # product of the protein pseudoreaction

# Atomic weights as in the MATLAB getBiomassFractions; the generic residue R weighs 0.
_ELEMENT_WEIGHTS = {
    "C": 12.01, "H": 1.008, "N": 14.007, "O": 15.999, "P": 30.974,
    "S": 32.06, "R": 0.0, "Fe": 55.845, "K": 39.098, "Na": 22.99,
    "Cl": 35.45, "Mn": 54.938, "Zn": 65.38, "Ca": 40.078, "Mg": 24.305,
    "Cu": 63.546,
}
_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]*)(\d*)")


@functools.lru_cache(maxsize=1)
def _ids() -> dict[str, Any]:
    """The canonical identifiers of ``data/yeastgem/ids.yml``."""
    with open(find_repo_root() / "data" / "yeastgem" / "ids.yml", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def condition_path(name: str, *, conditions_dir: Path | None = None) -> Path:
    """The file of the environment ``name``: ``data/conditions/<name>.yml``, or ``name``
    itself when it is a path to a ``.yml`` file. FileNotFoundError if there is none."""
    path = Path(name)
    if path.suffix != ".yml":
        base = Path(conditions_dir) if conditions_dir else find_repo_root() / "data" / "conditions"
        path = base / f"{name}.yml"
    if not path.is_file():
        raise FileNotFoundError(f"No environment file {path}")
    return path


def load_condition(name: str, *, conditions_dir: Path | None = None) -> dict[str, Any]:
    """Read ``data/conditions/<name>.yml`` (or a path to such a file) into a dict."""
    return _load_condition_file(condition_path(name, conditions_dir=conditions_dir))


def apply(model: cobra.Model, name: str) -> cobra.Model:
    """Apply the environment ``name`` to ``model`` in place and return it."""
    return apply_condition(model, condition_path(name))


def _find(collection, identifier: Any, kind: str):
    """The reaction or metabolite ``identifier``; ValueError if it is not in the model."""
    if not isinstance(identifier, str) or identifier not in collection:
        raise ValueError(f"{kind} {identifier!r} is not in the model.")
    return collection.get_by_id(identifier)


def change_amino_acid_ratio(
    model: cobra.Model, *, aerobic: bool = True, aa_tsv: Path | str | None = None
) -> cobra.Model:
    """Replace the amino-acid ratios of the protein pseudoreaction and rescale
    it to the previous protein mass (``changeAminoAcidRatio.m``)."""
    _apply_amino_acid_plan(model, *_amino_acid_plan(model, aerobic=aerobic, aa_tsv=aa_tsv))
    return model


def _amino_acid_plan(
    model: cobra.Model, *, aerobic: bool, aa_tsv: Path | str | None = None
) -> tuple[cobra.Reaction, list[tuple[cobra.Metabolite, cobra.Metabolite, float]],
           float, cobra.Metabolite]:
    """What :func:`change_amino_acid_ratio` sets, with every metabolite looked up
    and weighed, so that a missing metabolite or formula raises before the model
    is changed."""
    ids = _ids()
    rxn = _find(model.reactions, ids["protein_rxn"], "Reaction")
    proton = _find(model.metabolites, ids["proton_met"], "Metabolite")
    column = 4 if aerobic else 5
    path = Path(aa_tsv) if aa_tsv else (
        find_repo_root() / "data" / "physiology" / "aminoAcid_Bjorkeroth2020.tsv")
    ratios = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for row in reader:
            if row and row[0].strip():
                ratios.append((_find(model.metabolites, row[1], "Metabolite"),
                               _find(model.metabolites, row[2], "Metabolite"),
                               float(row[column])))
    for substrate, _, _ in ratios:
        _formula_weight(substrate)
    return rxn, ratios, _protein_mass(model), proton


def _apply_amino_acid_plan(model, rxn, ratios, target, proton) -> None:
    for substrate, product, ratio in ratios:
        _set_coefficient(rxn, substrate, -ratio)
        _set_coefficient(rxn, product, ratio)
    factor = target / _protein_mass(model)
    deltas = {
        m: (factor - 1.0) * c for m, c in rxn.metabolites.items() if m.name != _PROTEIN_MET_NAME
    }
    if deltas:
        rxn.add_metabolites(deltas, combine=True)
    _rebalance_charge(rxn, proton, unknown_as_zero=True)


# --- helpers ----------------------------------------------------------

def _set_coefficient(rxn: cobra.Reaction, met: cobra.Metabolite, value: float) -> None:
    """Set an absolute coefficient (MATLAB ``S(i,j) = value``); 0 removes ``met``."""
    change = float(value) - rxn.metabolites.get(met, 0.0)
    if change != 0.0:
        rxn.add_metabolites({met: change}, combine=True)


def _rebalance_charge(
    rxn: cobra.Reaction, balance_met: cobra.Metabolite, *, unknown_as_zero: bool = False
) -> None:
    """Set ``balance_met``'s coefficient so that ``rxn`` is charge balanced.
    A metabolite without charge counts as 0 ('omitnan' in MATLAB), with a
    warning unless ``unknown_as_zero``."""
    _set_coefficient(rxn, balance_met, 0.0)
    unknown = sorted(m.id for m in rxn.metabolites if m.charge is None)
    if unknown and not unknown_as_zero:
        warnings.warn(
            f"Charge balance of {rxn.id}: no charge for {', '.join(unknown)}, counted as 0.",
            stacklevel=3,
        )
    total = sum((m.charge or 0) * c for m, c in rxn.metabolites.items())
    _set_coefficient(rxn, balance_met, -total)


def _protein_mass(model: cobra.Model) -> float:
    """Protein fraction [g/gDW] (sumBioMass.m): substrate MWs of the protein
    pseudoreaction, two protons (2.016) removed per charged tRNA."""
    rxn = model.reactions.get_by_id(_ids()["protein_rxn"])
    return sum(
        -c * (_formula_weight(m) - 2.016) for m, c in rxn.metabolites.items() if c < 0
    ) / 1000.0


def _formula_weight(met: cobra.Metabolite) -> float:
    if not met.formula:
        raise ValueError(f"Biomass metabolite {met.id} has no formula.")
    weight = 0.0
    for element, count in _FORMULA_TOKEN.findall(met.formula):
        if element not in _ELEMENT_WEIGHTS:
            raise ValueError(f"Unknown element {element!r} in formula {met.formula!r}.")
        weight += (int(count) if count else 1) * _ELEMENT_WEIGHTS[element]
    return weight
