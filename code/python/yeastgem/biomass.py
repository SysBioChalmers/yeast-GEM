"""Yeast-specific biomass helpers — wrappers over raven_toolbox.biomass.

The generic mechanism (sum / scale / rescale / set_gam) lives upstream.
This module configures it with the yeast layout (``data/yeastgem/ids.yml``)
and adds the one yeast-only operation: :func:`change_amino_acid_ratio`,
which rewrites the protein pseudoreaction from
``data/physiology/aminoAcid_Bjorkeroth2020.tsv``.

The legacy MATLAB names (``sumBioMass`` etc.) are intentionally not
mirrored — the upstream API names (``sum_biomass`` etc.) are cleaner
and the local wrappers just hand them the yeast :class:`BiomassConfig`.
"""
from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path

import cobra
from raven_toolbox.biomass import (
    BiomassComponent,
    BiomassConfig,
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

from yeastgem.conditions import apply as _apply_condition
from yeastgem.conditions import change_amino_acid_ratio as _change_amino_acid_ratio
from yeastgem.config import load_ids


@lru_cache(maxsize=1)
def yeast_biomass_config() -> BiomassConfig:
    """Build a :class:`BiomassConfig` from ``data/yeastgem/ids.yml``."""
    ids = load_ids()
    components = tuple(
        BiomassComponent(
            name=c.name,
            pseudoreaction_name=ids.pseudoreaction_names[c.name],
            mass_strategy=c.mass_strategy,  # type: ignore[arg-type]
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
    by ``factor`` and rebalance H+.

    Yeast-specific aggregation: ``component='lipid'`` rescales both
    ``lipid_backbone`` and ``lipid_chain`` together (mirroring the
    legacy MATLAB ``rescalePseudoReaction``).
    """
    cfg = yeast_biomass_config()
    if component == "lipid":
        _ra_rescale_pseudoreaction(model, cfg, "lipid_backbone", factor)
        # lipid_chain is not in the default config (it doesn't contribute
        # to the mass total). Look it up from ids.yml + apply by name.
        _rescale_named_pseudoreaction(model, "lipid chain pseudoreaction", factor)
    else:
        _ra_rescale_pseudoreaction(model, cfg, component, factor)


def set_gam(
    model: cobra.Model,
    value: float,
    *,
    ngam: float | None = None,
) -> None:
    """Set GAM (and optionally NGAM) on the yeast-GEM biomass pseudoreaction.

    NGAM is the reaction whose name is "non-growth associated maintenance
    reaction" (yeast-GEM convention); pass ``ngam`` to fix its bounds at
    ``(ngam, ngam)``. The cofactor metabolite set comes from
    ``ids.yml::gam_cofactors``.
    """
    ids = load_ids()
    ngam_rxn = None
    if ngam is not None:
        # NGAM rxn is looked up by name to mirror the legacy MATLAB.
        for rxn in model.reactions:
            if rxn.name == "non-growth associated maintenance reaction":
                ngam_rxn = rxn.id
                break
        if ngam_rxn is None:
            raise ValueError(
                "Could not find a reaction named "
                "'non-growth associated maintenance reaction' in the model."
            )
    _ra_set_gam(
        model, value,
        biomass_rxn=ids.biomass_rxn,
        cofactor_met_names=tuple(ids.gam_cofactors),
        ngam_rxn=ngam_rxn,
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


# --- helpers ----------------------------------------------------------

def _rescale_named_pseudoreaction(
    model: cobra.Model,
    pseudoreaction_name: str,
    factor: float,
) -> None:
    """Rescale a pseudoreaction located by ``model.reactions[*].name``.

    Used for the yeast lipid_chain aggregation case where the
    component isn't in the BiomassConfig (lipid_chain doesn't
    contribute mass) but still needs to be rescaled in lock-step with
    lipid_backbone. Mirrors :func:`raven_toolbox.biomass.rescale_pseudoreaction`
    in shape, but identifies the rxn by name and treats every
    metabolite as a "substrate" (the matching product check is
    elided because the lipid-chain product is unique to the rxn).
    """
    cfg = yeast_biomass_config()
    proton_met = model.metabolites.get_by_id(cfg.proton_met)

    rxn = next((r for r in model.reactions if r.name == pseudoreaction_name), None)
    if rxn is None:
        return  # no-op if the pseudoreaction is absent

    # Treat "the metabolite whose name appears after 'lipid '" as the
    # product to mirror rescale_pseudoreaction's logic; for any other
    # use case the caller would go through the BiomassConfig path.
    product_name = pseudoreaction_name.removesuffix(" pseudoreaction")
    deltas = {}
    for met, coef in rxn.metabolites.items():
        if met.name == product_name:
            continue
        deltas[met] = (factor - 1.0) * coef
    if deltas:
        rxn.add_metabolites(deltas, combine=True)

    _set_coefficient(rxn, proton_met, 0.0)
    total_charge = sum((m.charge or 0) * c for m, c in rxn.metabolites.items())
    _set_coefficient(rxn, proton_met, -total_charge)


def _set_coefficient(rxn: cobra.Reaction, met: cobra.Metabolite, value: float) -> None:
    current = rxn.metabolites.get(met, 0.0)
    delta = float(value) - current
    if delta != 0:
        rxn.add_metabolites({met: delta}, combine=True)


#: Degree of reduction of the biomass of S. cerevisiae, 4.2 per C-mol (Lange and
#: Heijnen 2001, https://doi.org/10.1002/bit.10054).
EXPERIMENTAL_DEGREE_OF_REDUCTION = 4.2

# Degree of reduction per element, with NH3 as the nitrogen reference (Roels 1983).
_REDUCTION_PER_ELEMENT = {"C": 4, "H": 1, "O": -2, "N": -3, "S": 6, "P": 5}


def degree_of_reduction(
    model: cobra.Model,
    growth: float = 0.1,
    medium: str = "minimal_Y6",
    glucose_exchange: str = "r_1714",
    growth_exchange: str = "r_2111",
) -> tuple[float, float]:
    """Degree of reduction of the biomass made by the model, from its exchange fluxes.

    Everything that is taken up or secreted passes an exchange reaction, so the
    biomass made at a given growth rate has the elemental composition and the
    charge of what has entered the model minus what has left it. The model grows at
    ``growth`` (h-1) in ``medium`` with glucose uptake minimised, and the
    degree of reduction per C-mol is

        sum(v_i * DR_i) / sum(v_i * C_i)   over the exchange reactions i,

    except the growth exchange. Here v_i is the net uptake of the metabolite
    (negative for secretion), C_i its carbon atoms and DR_i its degree of
    reduction: 4 per C, 1 per H, -2 per O, -3 per N, 6 per S, 5 per P and -1 per
    positive charge (Roels 1983).

    Returns the degree of reduction (per C-mol) and the biomass made (C-mol per gDW).
    """
    m = model.copy()
    _apply_condition(m, medium)
    m.reactions.get_by_id(growth_exchange).bounds = (growth, growth)
    m.reactions.get_by_id(glucose_exchange).lower_bound = -10
    m.objective = glucose_exchange
    m.objective_direction = "max"
    flux = m.optimize().fluxes

    carbon = reduction = 0.0
    for rxn in m.exchanges:
        if rxn.id == growth_exchange:
            continue
        (met, coefficient), = rxn.metabolites.items()
        v = flux[rxn.id] * coefficient  # net uptake is positive
        atoms = {
            el: float(n or 1)
            for el, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", met.formula or "")
        }
        carbon += v * atoms.get("C", 0.0)
        reduction += v * (
            sum(n * _REDUCTION_PER_ELEMENT.get(el, 0) for el, n in atoms.items())
            - (met.charge or 0)
        )
    return reduction / carbon, carbon / growth / 1000
