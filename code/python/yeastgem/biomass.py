"""Yeast-specific biomass helpers — wrappers over raven_toolbox.biomass.

The generic mechanism (sum / scale / rescale / set_gam) lives upstream.
This module configures it with the yeast layout (``data/yeastgem/config.yml``)
and adds the one yeast-only operation: :func:`change_amino_acid_ratio`,
which rewrites the protein pseudoreaction from
``data/physiology/aminoAcid_Bjorkeroth2020.tsv``.

The legacy MATLAB names (``sumBioMass`` etc.) are intentionally not
mirrored — the upstream API names (``sum_biomass`` etc.) are cleaner
and the local wrappers just hand them the yeast :class:`BiomassConfig`.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import cobra
from raven_toolbox.biomass import (
    BiomassComponent,
    BiomassConfig,
    LinkedPseudoreaction,
)
from raven_toolbox.biomass import (
    rescale_pseudoreaction as _ra_rescale_pseudoreaction,
)
from raven_toolbox.biomass import (
    scale_biomass as _ra_scale_biomass,
)
from raven_toolbox.biomass import (
    set_gam as _ra_set_gam,
)
from raven_toolbox.biomass import (
    sum_biomass as _ra_sum_biomass,
)

from yeastgem.conditions import change_amino_acid_ratio as _change_amino_acid_ratio
from yeastgem.config import load_config


@lru_cache(maxsize=1)
def yeast_biomass_config() -> BiomassConfig:
    """Build a :class:`BiomassConfig` from ``data/yeastgem/config.yml``."""
    ids = load_config()
    components = tuple(
        BiomassComponent(
            name=c.name,
            pseudoreaction_name=ids.pseudoreaction_names[c.name],
            mass_strategy=c.mass_strategy,  # type: ignore[arg-type]
            metabolite_name=c.metabolite_name,
            scale_with=tuple(LinkedPseudoreaction(r, m) for r, m in c.scale_with),
        )
        for c in ids.biomass_components
    )
    return BiomassConfig(
        biomass_rxn=ids.biomass_rxn,
        proton_met=ids.proton_met,
        components=components,
    )


def sum_biomass(model: cobra.Model) -> dict[str, float]:
    """Mass fraction (g/gDW) per yeast-GEM biomass component, plus total."""
    return _ra_sum_biomass(model, yeast_biomass_config())


def scale_biomass(
    model: cobra.Model,
    component: str,
    new_value: float,
    *,
    balance_out: str | None = None,
) -> None:
    """Scale a biomass component to a target g/gDW.

    With ``balance_out`` set, the second component is adjusted so the
    biomass total stays at 1 g/gDW.
    """
    _ra_scale_biomass(
        model, yeast_biomass_config(), component, new_value,
        balance_out=balance_out,
    )


def rescale_pseudoreaction(
    model: cobra.Model,
    component: str,
    factor: float,
) -> None:
    """Multiply the substrate coefficients of a component pseudoreaction
    by ``factor`` and rebalance H+. The lipid chain pseudoreaction is rescaled together with
    ``lipid_backbone`` (``scale_with`` in ``config.yml``)."""
    _ra_rescale_pseudoreaction(model, yeast_biomass_config(), component, factor)


def set_gam(
    model: cobra.Model,
    value: float,
    *,
    ngam: float | None = None,
) -> None:
    """Set GAM (and optionally NGAM) on the yeast-GEM biomass pseudoreaction.

    NGAM is the reaction ``config.yml::ngam_rxn``; pass ``ngam`` to fix its bounds at
    ``(ngam, ngam)``. The cofactor metabolite set comes from
    ``config.yml::gam_cofactors``.
    """
    ids = load_config()
    _ra_set_gam(
        model, value,
        biomass_rxn=ids.biomass_rxn,
        cofactor_met_names=tuple(ids.gam_cofactors),
        ngam_rxn=ids.ngam_rxn if ngam is not None else None,
        ngam_value=ngam,
    )


def change_amino_acid_ratio(
    model: cobra.Model,
    *,
    aerobic: bool = True,
    aa_tsv: Path | str | None = None,
) -> cobra.Model:
    """Switch the protein pseudoreaction's amino-acid ratios
    (``changeAminoAcidRatio.m``). Same function as
    :func:`yeastgem.conditions.change_amino_acid_ratio`, which the
    environments use."""
    return _change_amino_acid_ratio(model, aerobic=aerobic, aa_tsv=aa_tsv)
