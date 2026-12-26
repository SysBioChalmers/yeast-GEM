"""Tests of ``yeastgem.biomass`` and of the raven-toolbox biomass functions with the
yeast configuration, against the real yeast-GEM model.

Unit-level coverage of the generic biomass mechanism lives upstream in
``raven_toolbox/tests/test_biomass.py``; here we just confirm that the
yeast config (loaded from ``data/yeastgem/config.yml``) talks to the
upstream API correctly on the real ~4100-reaction model.
"""
from __future__ import annotations

import pytest
from raven_toolbox.biomass import rescale_pseudoreaction, scale_biomass, set_gam, sum_biomass

from yeastgem import biomass, conditions
from yeastgem.config import load_config

CFG = biomass.yeast_biomass_config()


def test_yeast_biomass_config_components(model):
    cfg = biomass.yeast_biomass_config()
    names = {c.name for c in cfg.components}
    # Mirrors config.yml::biomass_components.
    assert names == {
        "protein", "carbohydrate", "RNA", "DNA",
        "lipid_backbone", "ion", "cofactor",
    }


def test_sum_biomass_components_present(model):
    """Every configured component plus the total must be in the output."""
    out = sum_biomass(model.copy(), CFG)
    assert set(out) == {
        "protein", "carbohydrate", "RNA", "DNA",
        "lipid_backbone", "ion", "cofactor", "total",
    }
    assert out["total"] > 0.5  # yeast biomass sums close to 1 g/gDW


def test_sum_biomass_total_within_realistic_range(model):
    out = sum_biomass(model.copy(), CFG)
    # yeast-GEM's biomass equation sums to ~1.0 by design.
    assert out["total"] == pytest.approx(1.0, abs=0.05)


def test_scale_biomass_lands_on_target(model):
    mutated = model.copy()
    before = sum_biomass(mutated, CFG)["protein"]
    target = before * 0.9
    scale_biomass(mutated, CFG, "protein", target)
    after = sum_biomass(mutated, CFG)["protein"]
    assert after == pytest.approx(target, rel=1e-6)


def test_scale_biomass_with_balance_keeps_total(model):
    mutated = model.copy()
    scale_biomass(mutated, CFG, "protein", 0.5, balance_out="carbohydrate")
    out = sum_biomass(mutated, CFG)
    assert out["total"] == pytest.approx(1.0, rel=1e-4)


def test_set_gam_scales_cofactor_coefficients(model):
    mutated = model.copy()
    bio = mutated.reactions.get_by_id("r_4041")
    atp_met = next(m for m in bio.metabolites if m.name == "ATP")
    before = bio.metabolites[atp_met]
    new_gam = 80
    ids = load_config()
    set_gam(
        mutated, new_gam, biomass_rxn=ids.biomass_rxn,
        cofactor_met_names=tuple(ids.gam_cofactors),
    )
    expected_sign = 1 if before > 0 else -1
    assert bio.metabolites[atp_met] == pytest.approx(expected_sign * new_gam)


def test_change_amino_acid_ratio_anaerobic_changes_protein_stoich(model):
    mutated = model.copy()
    rxn = mutated.reactions.get_by_id("r_4047")
    # Pick a tRNA we know is in the AA file (alanine, s_0404).
    sub = mutated.metabolites.get_by_id("s_0404")
    before = rxn.metabolites.get(sub, 0)

    conditions.change_amino_acid_ratio(mutated, aerobic=False)
    after = rxn.metabolites.get(sub, 0)
    # The aerobic and anaerobic columns differ → coefficient should change.
    assert after != pytest.approx(before)


def test_change_amino_acid_ratio_preserves_protein_mass(model):
    """The function should rescale protein content back to its
    pre-switch value via :func:`scale_biomass`."""
    mutated = model.copy()
    before_protein = sum_biomass(mutated, CFG)["protein"]
    conditions.change_amino_acid_ratio(mutated, aerobic=False)
    after_protein = sum_biomass(mutated, CFG)["protein"]
    assert after_protein == pytest.approx(before_protein, rel=1e-4)


def test_degree_of_reduction_matches_experiment(model):
    """The biomass has the experimental degree of reduction of 4.2 per C-mol
    (Lange and Heijnen 2001, https://doi.org/10.1002/bit.10054), calculated from the
    exchange fluxes at a growth rate of 0.1 h-1 in minimal medium."""
    degree, cmol = biomass.degree_of_reduction(model)
    assert degree == pytest.approx(biomass.EXPERIMENTAL_DEGREE_OF_REDUCTION, abs=0.05)
    # about 0.041 C-mol per gDW (24.4 g per C-mol)
    assert cmol == pytest.approx(0.041, abs=0.002)


def test_rescale_lipid_backbone_scales_the_chain_with_it(model):
    mutated = model.copy()
    by_name = {r.name: r for r in mutated.reactions}
    backbone = by_name["lipid backbone pseudoreaction"]
    chain = by_name["lipid chain pseudoreaction"]
    before = {r.id: dict(r.metabolites) for r in (backbone, chain)}
    rescale_pseudoreaction(mutated, CFG, "lipid_backbone", 2.0)
    for rxn, product in ((backbone, "lipid backbone"), (chain, "lipid chain")):
        for met, coef in before[rxn.id].items():
            if met.name == product:
                # the product keeps its coefficient
                assert rxn.metabolites[met] == pytest.approx(coef)
            elif not met.charge:
                assert rxn.metabolites[met] == pytest.approx(2 * coef)
        total_charge = sum((m.charge or 0) * c for m, c in rxn.metabolites.items())
        assert total_charge == pytest.approx(0)
