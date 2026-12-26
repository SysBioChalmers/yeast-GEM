"""Tests for ``yeastgem.conditions`` (data-driven condition presets)."""
from __future__ import annotations

import cobra
import pytest
from raven_toolbox.comparison import diff_models as compare_models

from yeastgem import conditions

# --- data-file shape checks (no model load needed) --------------------

def test_minimal_Y6_loads():
    cfg = conditions.load_condition("minimal_Y6")
    assert cfg["name"] == "minimal_Y6"
    assert cfg["prelude"]["reset_exchanges"] == "out"
    assert cfg["expected_uptake_count"] == 15


def test_anaerobic_loads():
    cfg = conditions.load_condition("anaerobic")
    assert cfg["name"] == "anaerobic"
    # The amino acid composition is not part of an environment
    assert "amino_acid_ratio" not in cfg
    assert cfg["cofactor_pseudoreaction"]["rxn_id"] == "r_4598"
    assert cfg["biomass_stoichiometry_delta"]["rxn_id"] == "r_4041"


def test_glycine_nitrogen_loads():
    cfg = conditions.load_condition("glycine_nitrogen")
    assert cfg["name"] == "glycine_nitrogen"
    assert {b["rxn"] for b in cfg["bounds"]} == {"r_0501", "r_0507", "r_0509"}


def test_nitrogen_limitation_loads():
    cfg = conditions.load_condition("nitrogen_limitation")
    assert cfg["name"] == "nitrogen_limitation"


def test_unknown_condition_raises():
    with pytest.raises(FileNotFoundError):
        conditions.load_condition("does_not_exist")


# --- application checks (need the model) ------------------------------

def test_apply_glycine_nitrogen_sets_bounds(model):
    mutated = model.copy()
    conditions.apply(mutated, "glycine_nitrogen")
    for rxn_id in ("r_0501", "r_0507", "r_0509"):
        rxn = mutated.reactions.get_by_id(rxn_id)
        assert rxn.lower_bound == 0
        assert rxn.upper_bound == 1000


def test_apply_nitrogen_limitation_sets_bounds(model):
    mutated = model.copy()
    conditions.apply(mutated, "nitrogen_limitation")
    assert mutated.reactions.get_by_id("r_0472").upper_bound == 1000
    for rxn_id in ("r_0501", "r_0507", "r_0509"):
        assert mutated.reactions.get_by_id(rxn_id).lower_bound == 0
        assert mutated.reactions.get_by_id(rxn_id).upper_bound == 1000


def test_apply_carnitine_opens_shuttle(model):
    mutated = model.copy()
    assert mutated.reactions.get_by_id("r_0252").upper_bound == 0
    conditions.apply(mutated, "carnitine")
    assert mutated.reactions.get_by_id("r_0252").upper_bound == 1000
    assert mutated.reactions.get_by_id("r_1545").lower_bound == -1000


@pytest.mark.parametrize("preset", ["glycine_nitrogen", "nitrogen_limitation"])
@pytest.mark.parametrize("environment", [None, "anaerobic"])
def test_nitrogen_presets_keep_the_model_growing(model, preset, environment):
    """The presets open reactions, so growth is feasible and does not fall."""
    mutated = model.copy()
    if environment:
        conditions.apply(mutated, environment)
    before = mutated.slim_optimize()
    conditions.apply(mutated, preset)
    after = mutated.slim_optimize()
    assert before > 1e-6
    assert after >= before - 1e-9


def test_apply_minimal_Y6_caps_glucose_and_zeros_bicarbonate(model):
    mutated = model.copy()
    conditions.apply(mutated, "minimal_Y6")
    glucose = mutated.reactions.get_by_id("r_1714")
    assert glucose.lower_bound == -1
    bicarbonate = mutated.reactions.get_by_id("r_1663")
    assert bicarbonate.lower_bound == 0
    assert bicarbonate.upper_bound == 0
    # Allowed uptakes (sample a few)
    for rxn_id in ("r_1654", "r_1992", "r_2005", "r_2060"):
        assert mutated.reactions.get_by_id(rxn_id).lower_bound == -1000


def test_apply_minimal_Y6_resets_all_exchanges(model):
    """Prelude should set all "out" exchanges to (lb=0, ub=1000) before
    the targeted overrides — confirmed by the bicarbonate/oxygen path."""
    mutated = model.copy()
    # Pick an exchange that the condition does NOT touch and verify the
    # prelude zeroed its lb (uptake blocked) and capped its ub at 1000.
    untouched_exchange = next(
        r for r in mutated.exchanges
        if r.id not in {b["rxn"] for b in conditions.load_condition("minimal_Y6")["bounds"]}
    )
    conditions.apply(mutated, "minimal_Y6")
    assert untouched_exchange.lower_bound == 0
    assert untouched_exchange.upper_bound == 1000


def test_apply_anaerobic_runs_end_to_end(model):
    """The anaerobic environment as a whole. The resulting model must have O2 uptake
    blocked, ergosterol uptake allowed, MDH2 blocked, and the cofactor
    pseudoreaction's heme coefficient set to zero."""
    mutated = model.copy()
    conditions.apply(mutated, "anaerobic")
    assert mutated.reactions.get_by_id("r_1992").lower_bound == 0   # O2 blocked
    assert mutated.reactions.get_by_id("r_1757").lower_bound == -1000  # ergosterol
    assert mutated.reactions.get_by_id("r_0714").bounds == (0, 0)   # MDH2
    cofac = mutated.reactions.get_by_id("r_4598")
    heme = mutated.metabolites.get_by_id("s_3714")
    assert cofac.metabolites.get(heme, 0) == 0


def test_apply_is_idempotent_for_glycine(model):
    """Applying glycine_nitrogen twice must produce the same model."""
    once = model.copy()
    conditions.apply(once, "glycine_nitrogen")
    twice = model.copy()
    conditions.apply(twice, "glycine_nitrogen")
    conditions.apply(twice, "glycine_nitrogen")
    report = compare_models(once, twice)
    assert report.equal, report


# --- partial-anaerobic checks on the real model ---------------------
#
# Single steps of the anaerobic environment, to catch ID drift (heme a,
# FADH2 / FAD / H+, biomass reaction).


def test_anaerobic_cofactor_step_removes_heme_on_real_model(model):
    """Apply only the cofactor step. The cofactor pseudoreaction (r_4598) should lose heme a
    (s_3714)."""
    mutated = model.copy()
    cofac = mutated.reactions.get_by_id("r_4598")
    heme = mutated.metabolites.get_by_id("s_3714")
    assert heme in cofac.metabolites

    full_cfg = conditions.load_condition("anaerobic")
    sub_cfg = {"cofactor_pseudoreaction": full_cfg["cofactor_pseudoreaction"]}
    conditions.apply_condition(mutated, sub_cfg)
    assert cofac.metabolites.get(heme, 0) == 0


def test_anaerobic_biomass_step_adds_fadh2_on_real_model(model):
    """Same idea for the biomass stoichiometry delta block."""
    mutated = model.copy()
    bio = mutated.reactions.get_by_id("r_4041")
    fadh2 = mutated.metabolites.get_by_id("s_0689")
    fad = mutated.metabolites.get_by_id("s_0687")
    proton = mutated.metabolites.get_by_id("s_0794")

    before = {
        fadh2.id: bio.metabolites.get(fadh2, 0),
        fad.id: bio.metabolites.get(fad, 0),
        proton.id: bio.metabolites.get(proton, 0),
    }

    full_cfg = conditions.load_condition("anaerobic")
    sub_cfg = {"biomass_stoichiometry_delta": full_cfg["biomass_stoichiometry_delta"]}
    conditions.apply_condition(mutated, sub_cfg)

    after = bio.metabolites
    assert after[fadh2] == pytest.approx(before[fadh2.id] + 0.08)
    assert after[fad] == pytest.approx(before[fad.id] - 0.08)
    # 11 protons of the extra ATP hydrolysis, -0.16 for the FADH2.
    assert after[proton] == pytest.approx(before[proton.id] + 10.84)


def test_load_condition_follows_yeast_gem_path(tmp_path, monkeypatch):
    (tmp_path / "data" / "conditions").mkdir(parents=True)
    (tmp_path / "data" / "conditions" / "test_env.yml").write_text("name: test_env\n")
    monkeypatch.setenv("YEAST_GEM_PATH", str(tmp_path))
    assert conditions.load_condition("test_env")["name"] == "test_env"


def test_load_condition_from_path(tmp_path):
    path = tmp_path / "my_env.yml"
    path.write_text("name: my_env\nbounds:\n  - { rxn: r_1992, lb: 0 }\n")
    assert conditions.load_condition(str(path))["bounds"][0]["rxn"] == "r_1992"


# --- environments on a small model ------------------------------------

def _toy_model() -> cobra.Model:
    """A -> B with an exchange of A (A =>), an import of B (=> B) and H+."""
    a = cobra.Metabolite("a", compartment="c", charge=0)
    b = cobra.Metabolite("b", compartment="c", charge=-1)
    x = cobra.Metabolite("x", compartment="c")  # without charge
    h = cobra.Metabolite("h", compartment="c", charge=1)
    model = cobra.Model("toy")
    ex_a = cobra.Reaction("EX_a", lower_bound=-5, upper_bound=7)
    ex_a.add_metabolites({a: -1})
    in_b = cobra.Reaction("IN_b", lower_bound=-3, upper_bound=4)
    in_b.add_metabolites({b: 1})
    r = cobra.Reaction("R", lower_bound=-10, upper_bound=10)
    r.add_metabolites({a: -1, b: 1})
    pseudo = cobra.Reaction("P", lower_bound=0, upper_bound=1000)
    pseudo.add_metabolites({a: -1, x: -1, b: 1, h: 0.5})
    model.add_reactions([ex_a, in_b, r, pseudo])
    return model


def _state(model):
    return ({r.id: r.bounds for r in model.reactions},
            {r.id: dict(r.metabolites) for r in model.reactions})


@pytest.mark.parametrize("reset, changed", [
    ("out", {"EX_a"}), ("in", {"IN_b"}), ("all", {"EX_a", "IN_b"}),
])
def test_reset_exchanges_selects_by_the_side_without_products_or_substrates(reset, changed):
    model = _toy_model()
    before = {r.id: r.bounds for r in model.reactions}
    conditions.apply_condition(model, {"prelude": {"reset_exchanges": reset}})
    after = {r.id: r.bounds for r in model.reactions}
    assert {k for k in after if after[k] != before[k]} == changed
    assert all(after[k] == (0, 1000) for k in changed)


def test_bound_entries_of_one_reaction_are_combined_in_order():
    model = _toy_model()
    conditions.apply_condition(model, {"bounds": [
        {"rxn": "R", "lb": -1}, {"rxn": "R", "ub": 3}, {"rxn": "R", "lb": -2},
    ]})
    assert model.reactions.R.bounds == (-2, 3)


def test_uptake_count_warns_only_on_a_difference():
    cfg = {"bounds": [{"rxn": "R", "lb": -1000}], "expected_uptake_count": 1}
    conditions.apply_condition(_toy_model(), cfg)
    with pytest.warns(UserWarning, match="Expected 2 uptake reactions, applied 1"):
        conditions.apply_condition(_toy_model(), {**cfg, "expected_uptake_count": 2})


def test_charge_balance_with_a_metabolite_without_charge_is_an_error():
    # As RAVEN's applyCondition: the balance is unknown, not zero
    model = _toy_model()
    cfg = {"cofactor_pseudoreaction": {"rxn_id": "P", "charge_balance_met": "h"}}
    with pytest.raises(ValueError, match="x"):
        conditions.apply_condition(model, cfg)


def test_an_environment_does_not_change_the_amino_acid_composition(model):
    """The anaerobic environment leaves the protein pseudoreaction as it was;
    change_amino_acid_ratio sets the anaerobic composition separately."""
    mutated = model.copy()
    protein = dict(mutated.reactions.get_by_id("r_4047").metabolites)
    conditions.apply(mutated, "anaerobic")
    assert dict(mutated.reactions.get_by_id("r_4047").metabolites) == protein
    conditions.change_amino_acid_ratio(mutated, aerobic=False)
    assert dict(mutated.reactions.get_by_id("r_4047").metabolites) != protein
