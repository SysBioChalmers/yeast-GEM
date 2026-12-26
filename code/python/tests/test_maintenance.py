"""Tests for ``yeastgem.maintenance`` (GAM and NGAM: data, model values, fit)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from raven_toolbox.biomass import (
    huber_loss,
    log_ratio,
    min_uptake,
    ngam_from_maintenance_coefficient,
    uptake_grid,
)

from yeastgem import conditions, maintenance

# GAM and NGAM of the model, in both oxygen regimes: the fitted values of
# data/physiology/maintenanceFit.tsv.
GAM, NGAM = 47.5, 0.865


def _charge(model, rxn_id):
    rxn = model.reactions.get_by_id(rxn_id)
    return sum((met.charge or 0) * coef for met, coef in rxn.metabolites.items())


# --- data files (no model needed) ------------------------------------------


def test_chemostat_data_shape():
    data = maintenance.load_chemostat_data()
    assert set(data["oxygen"]) == {"aerobic", "anaerobic"}
    assert set(data["source_type"]) <= {"table", "derived", "figure", "compiled"}
    assert data["glucose_uptake"].notna().all() and (data["glucose_uptake"] > 0).all()
    assert (data["D"] > 0).all() and (data["D"] < 0.4).all()
    assert data["reference"].notna().all()
    # Many studies, none dominating.
    per_study = data.groupby("reference").size()
    assert len(per_study) >= 20 and per_study.max() <= 0.25 * len(data)


def test_retentostat_data_shape():
    data = maintenance.load_retentostat_data()
    assert set(data["oxygen"]) == {"aerobic", "anaerobic"}
    assert (data["ms_glucose"] > 0).all()
    anaerobic = data[data["oxygen"] == "anaerobic"].iloc[0]
    expected = anaerobic["ms_glucose"] * anaerobic["atp_per_glucose"]
    assert anaerobic["m_atp"] == pytest.approx(expected)


def test_study_weights():
    data = pd.DataFrame({
        "reference": ["a"] * 4 + ["b"] * 4 + ["c"],
        "oxygen": ["aerobic"] * 9,
        "D": [0.1] * 9,
        "source_type": ["table"] * 4 + ["figure"] * 4 + ["table"],
    })
    w = maintenance.study_weights(data)
    assert w[:4] == pytest.approx(0.5)      # 1/sqrt(4)
    assert w[4:8] == pytest.approx(0.25)    # halved for figure values
    assert w[8] == pytest.approx(1.0)


# --- GAM and NGAM on the model ---------------------------------------------


def test_model_carries_the_fitted_values(model):
    assert maintenance.get_gam(model) == pytest.approx(GAM)
    assert model.reactions.get_by_id("r_4046").bounds == (NGAM, NGAM)


def test_fit_file_matches_the_model():
    fit = pd.read_csv(maintenance.FIT_FILE, sep="\t")
    assert len(fit) == 1
    row = fit.iloc[0]
    assert row["gam_p16"] <= GAM <= row["gam_p84"]
    assert abs(row["gam"] - GAM) <= 1.5
    assert abs(row["ngam"] - NGAM) <= 0.01


def test_anaerobic_environment_keeps_the_maintenance(model):
    anaerobic = model.copy()
    conditions.apply(anaerobic, "anaerobic")
    assert maintenance.get_gam(anaerobic) == pytest.approx(GAM)
    assert anaerobic.reactions.get_by_id("r_4046").bounds == (NGAM, NGAM)


def test_set_maintenance_reverts_and_keeps_the_charge_balance(model):
    charge = _charge(model, "r_4041")
    with model:
        maintenance.set_maintenance(model, 30.0, 0.2)
        assert maintenance.get_gam(model) == pytest.approx(30.0)
        assert model.reactions.get_by_id("r_4046").bounds == (0.2, 0.2)
        assert _charge(model, "r_4041") == pytest.approx(charge)
    assert maintenance.get_gam(model) == pytest.approx(GAM)
    assert model.reactions.get_by_id("r_4046").bounds == (NGAM, NGAM)


# --- simulation and fit ------------------------------------------------------


def test_uptake_at_zero_growth_is_proportional_to_ngam(model):
    with model:
        values = []
        for ngam in (0.5, 1.0):
            maintenance.set_maintenance(model, GAM, ngam)
            values.append(min_uptake(model, 0.0, maintenance.CONFIG))
    assert values[1] == pytest.approx(2 * values[0], rel=1e-6)


def test_joint_ngam_lies_between_the_two_regimes(model):
    """The NGAM of the model is one value for both regimes: the geometric mean of the
    NGAM that each measured maintenance coefficient implies on its own."""
    retentostat = maintenance.load_retentostat_data()
    models = maintenance.regime_models(model)
    ngams = maintenance.joint_ngam(models, retentostat)
    for oxygen in ("aerobic", "anaerobic"):
        ms = float(retentostat.loc[retentostat["oxygen"] == oxygen, "ms_glucose"].iloc[0])
        assert ngams[oxygen] == pytest.approx(
            ngam_from_maintenance_coefficient(models[oxygen], ms, maintenance.CONFIG))
    assert ngams["aerobic"] < ngams["joint"] < ngams["anaerobic"]
    assert ngams["joint"] == pytest.approx(NGAM, abs=0.01)


def test_chemostat_uptake_is_lowest_near_the_fitted_gam(model):
    """With NGAM fixed, the weighted loss over a few studies is smaller at the
    fitted GAM than at a GAM 15 mmol/gDW lower or higher."""
    data = maintenance.load_chemostat_data()
    data = data[(data["oxygen"] == "aerobic")
                & data["study"].isin(["Van Hoek 1998", "Overkamp 2000"])]
    data = data.reset_index(drop=True)
    gams = np.array([GAM - 15, GAM, GAM + 15])
    grid = uptake_grid(
        model, data, gams, NGAM, maintenance.CONFIG, growth_col="D",
        condition_setup=maintenance.set_chemostat_protein,
    )
    loss = huber_loss(log_ratio(
        grid, data["glucose_uptake"].to_numpy(dtype=float))).sum(axis=1)
    assert loss[1] < loss[0] and loss[1] < loss[2]
