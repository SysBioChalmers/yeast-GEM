"""Yeast-specific wrappers for raven-toolbox's annotation helpers.

The mechanism for SBO assignment lives in :mod:`raven_toolbox.annotation`.
This module configures it with the yeast-GEM data layout and the
bug-compat flag that keeps the model artifact byte-equivalent during the
migration. ΔG load/save are thin wrappers over
:func:`raven_toolbox.annotation.load_delta_g`/``save_delta_g``, which read
and write yeast-GEM's tab-separated ΔG tables.
"""
from __future__ import annotations

from pathlib import Path

import cobra
from raven_toolbox.annotation import (
    add_sbo_terms as _ra_add_sbo_terms,
)
from raven_toolbox.annotation import (
    load_delta_g as _ra_load_delta_g,
)
from raven_toolbox.annotation import (
    save_delta_g as _ra_save_delta_g,
)

from yeastgem.io import REPO_PATH

_DELTAG_DIR = REPO_PATH / "data" / "databases"
_MET_TSV = _DELTAG_DIR / "model_metDeltaG.tsv"
_RXN_TSV = _DELTAG_DIR / "model_rxnDeltaG.tsv"

# Key under which the ΔG value is stored in cobra ``notes``.
_DELTA_G_NOTE_KEY = "deltaG"


def add_sbo_terms(model: cobra.Model) -> cobra.Model:
    """Assign SBO terms with yeast-GEM defaults.

    Thin wrapper over :func:`raven_toolbox.annotation.add_sbo_terms`. The
    ``only_last_reaction_for_pseudo=True`` flag reproduces the legacy
    MATLAB ``addSBOterms.m`` typo (``for i = numel(model.rxns)``) so
    yeast-GEM stays byte-equivalent through the upstream migration.
    Fixing that bug is a future behaviour-change PR; flip this flag to
    ``False`` (the upstream default) once the change is lock-stepped
    with the MATLAB side.

    The genes get ``SBO:0000243`` from the upstream helper as well.
    """
    return _ra_add_sbo_terms(model, only_last_reaction_for_pseudo=True)


def load_delta_g(model: cobra.Model, *,
                 met_tsv: Path | str | None = None,
                 rxn_tsv: Path | str | None = None) -> cobra.Model:
    """Populate ΔG annotations on the model from the project tsvs.

    The tsv paths default to ``data/databases/model_{met,rxn}DeltaG.tsv``.
    Values land in ``entity.notes['deltaG']``.

    These are estimated, not curator-verified values, so they are never
    part of ``load_yeast_yaml``'s result or ``model/yeast-GEM.yml`` --
    call this explicitly if you want them.
    """
    met_tsv = Path(met_tsv) if met_tsv else _MET_TSV
    rxn_tsv = Path(rxn_tsv) if rxn_tsv else _RXN_TSV
    _ra_load_delta_g(model.metabolites, met_tsv, note_key=_DELTA_G_NOTE_KEY)
    _ra_load_delta_g(model.reactions, rxn_tsv, note_key=_DELTA_G_NOTE_KEY)
    return model


def save_delta_g(model: cobra.Model, *,
                 verbose: bool = False,
                 met_tsv: Path | str | None = None,
                 rxn_tsv: Path | str | None = None) -> None:
    """Persist ΔG annotations to the project tsvs.

    These are estimated, not curator-verified values, so they are never
    part of ``save_yeast_yaml``'s or ``commit_yeast_model``'s output --
    call this explicitly if you want to persist them.
    """
    met_tsv = Path(met_tsv) if met_tsv else _MET_TSV
    rxn_tsv = Path(rxn_tsv) if rxn_tsv else _RXN_TSV
    _ra_save_delta_g(model.metabolites, met_tsv, note_key=_DELTA_G_NOTE_KEY)
    _ra_save_delta_g(model.reactions, rxn_tsv, note_key=_DELTA_G_NOTE_KEY)
    if verbose:
        print(f"Wrote {met_tsv}")
        print(f"Wrote {rxn_tsv}")
