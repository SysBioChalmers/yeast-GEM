"""ATP maintenance (GAM and NGAM) of yeast-GEM: data files and the fit.

GAM is the ATP hydrolysed per gram of biomass formed (mmol/gDW), held in the ATP, water, ADP,
phosphate and proton coefficients of the biomass pseudoreaction. NGAM is the ATP hydrolysed per
hour and gram of biomass (mmol/gDW/h), held as the fixed flux of the non-growth associated
maintenance reaction. One GAM and one NGAM hold for both oxygen regimes. The pieces that fit
them, with their loss, study weights and resampling of studies, are
:func:`raven_toolbox.biomass.fit_gam` and :func:`raven_toolbox.biomass.bootstrap_gam`; this module
supplies what is specific to yeast-GEM:

* the data files in ``data/physiology``:
  ``maintenanceRetentostat.tsv`` has the maintenance coefficient of glucose (``ms_glucose``) in
  retentostats and in chemostats at very low growth rates, and ``maintenanceChemostats.tsv`` the
  glucose uptake of C-limited chemostats at the measured dilution rate ``D``, with the study of
  every row (``reference``), the origin of the value (``source_type``) and the protein content of
  the biomass where it was measured;
* the ids of the biomass pseudoreaction, the NGAM reaction and the cofactors (``CONFIG``, from
  ``data/yeastgem/config.yml``);
* the protein content of each chemostat, which is set in the biomass before the uptake is computed
  (:func:`set_chemostat_protein`);
* the two regimes, aerobic and anaerobic growth, with the model as it is used in each
  (:func:`regime_models`): one GAM and one NGAM are fitted to the data of both regimes
  together, each chemostat simulated in its own regime.

The uptake at a fixed growth rate does not depend on enzyme constraints as long as the cell is not
limited by enzyme capacity, which holds for all fitted chemostats (D below 0.3 1/h), so the fit
applies to the enzyme-constrained model as well.

Command line::

    python -m yeastgem.maintenance fit [--bootstrap N] [--write]
"""
from __future__ import annotations

import argparse
from dataclasses import asdict

import cobra
import numpy as np
import pandas as pd
from raven_toolbox.biomass import (
    MaintenanceConfig,
    MaintenanceFit,
    bootstrap_gam,
    fit_gam,
    huber_loss,
    ngam_from_maintenance_coefficient,
    scale_biomass,
)
from raven_toolbox.biomass import (
    get_gam as _get_gam,
)
from raven_toolbox.biomass import (
    set_gam as _set_gam,
)
from raven_toolbox.biomass import (
    study_weights as _study_weights,
)

from yeastgem import biomass, conditions
from yeastgem.config import load_config
from yeastgem.io import REPO_PATH, load_yeast_yaml

_DATA = REPO_PATH / "data" / "physiology"
CHEMOSTAT_FILE = _DATA / "maintenanceChemostats.tsv"
RETENTOSTAT_FILE = _DATA / "maintenanceRetentostat.tsv"
FIT_FILE = _DATA / "maintenanceFit.tsv"

_config = load_config()
CONFIG = MaintenanceConfig(
    biomass_rxn=_config.biomass_rxn,
    ngam_rxn=_config.ngam_rxn,
    growth_rxn="r_2111",
    substrate_exchange="r_1714",  # D-glucose exchange
    cofactor_met_names=tuple(_config.gam_cofactors),
)

# Studies whose units count half in the fit: values read from figures,
# and values taken from a compilation of other studies.
_HALF_WEIGHT = ("figure", "compiled")


# --- GAM and NGAM on the model ---------------------------------------------


def get_gam(model: cobra.Model) -> float:
    """GAM of the model (mmol/gDW): the size of the ATP coefficient of the biomass
    pseudoreaction. See :func:`raven_toolbox.biomass.get_gam`."""
    return _get_gam(model, biomass_rxn=CONFIG.biomass_rxn)


def set_maintenance(model: cobra.Model, gam: float, ngam: float) -> None:
    """Set GAM (mmol/gDW) and NGAM (mmol/gDW/h) of the model in place.

    This is :func:`raven_toolbox.biomass.set_gam` with ``keep_offsets_of`` set to ATP: the other
    GAM terms of the biomass pseudoreaction move by the same amount as ATP, so the proton
    coefficient keeps the offset that balances the charge of the other biomass terms. Inside
    ``with model:`` both changes revert on exit.
    """
    _set_gam(
        model, gam, biomass_rxn=CONFIG.biomass_rxn,
        cofactor_met_names=CONFIG.cofactor_met_names,
        ngam_rxn=CONFIG.ngam_rxn, ngam_value=ngam,
        keep_offsets_of=CONFIG.atp_met_name,
    )


# --- data ----------------------------------------------------------------


def load_chemostat_data(path=CHEMOSTAT_FILE) -> pd.DataFrame:
    """Read the C-limited chemostats: one row per dilution rate ``D`` (1/h) and study.

    Uptakes and productions are in mmol/gDW/h; ``protein`` is g/gDW where measured.
    """
    return pd.read_csv(path, sep="\t")


def load_retentostat_data(path=RETENTOSTAT_FILE) -> pd.DataFrame:
    """Read the maintenance coefficients of glucose measured at near-zero growth rates
    (``ms_glucose``, mmol/gDW/h), one row per oxygen regime."""
    return pd.read_csv(path, sep="\t")


def study_weights(data: pd.DataFrame) -> np.ndarray:
    """Weight of every row of the chemostat table: 1/sqrt(rows of its study), halved for
    values read from a figure or taken from a compilation. See
    :func:`raven_toolbox.biomass.study_weights`."""
    return _study_weights(
        data["reference"] + data["oxygen"],
        discounted=data["source_type"].isin(_HALF_WEIGHT),
    )


def set_chemostat_protein(model: cobra.Model, row: pd.Series) -> None:
    """Set the protein content of the biomass to the one measured in the
    chemostat of ``row`` (g/gDW), balanced with the carbohydrate content.
    Nothing changes where the content was not measured."""
    protein = row["protein"]
    if protein is not None and not np.isnan(protein):
        scale_biomass(model, biomass.yeast_biomass_config(), "protein", protein,
                      balance_out="carbohydrate")


# --- fit -------------------------------------------------------------------


def regime_models(model: cobra.Model) -> dict[str, cobra.Model]:
    """The model as it is used for aerobic and for anaerobic growth."""
    aerobic = model.copy()
    anaerobic = model.copy()
    conditions.apply(anaerobic, "anaerobic")
    return {"aerobic": aerobic, "anaerobic": anaerobic}


def joint_ngam(models: dict[str, cobra.Model], retentostats: pd.DataFrame) -> dict[str, float]:
    """The NGAM each regime's maintenance coefficient implies, and the one value for both.

    The joint NGAM is the geometric mean of the two, so it is equally far from each on a log
    scale. It is returned under the key ``"joint"``.
    """
    ngams = {}
    for oxygen, model in models.items():
        ms = float(retentostats.loc[retentostats["oxygen"] == oxygen, "ms_glucose"].iloc[0])
        ngams[oxygen] = ngam_from_maintenance_coefficient(model, ms, CONFIG)
    ngams["joint"] = float(np.exp(np.mean(np.log(list(ngams.values())))))
    return ngams


def fit(
    model: cobra.Model | None = None, *, bootstrap: int = 400, gams=None,
) -> tuple[MaintenanceFit, pd.DataFrame]:
    """Fit one NGAM from the retentostats and one GAM from the chemostats of both regimes.

    NGAM is :func:`joint_ngam`. GAM is the value of the grid with the smallest weighted Huber
    loss over the chemostats of both regimes together, each simulated with the model of its own
    regime at that NGAM; the spread comes from resampling the studies
    (:func:`raven_toolbox.biomass.bootstrap_gam`).

    ``model`` defaults to the yeast-GEM of the repository. ``bootstrap`` is the number of
    resamplings and ``gams`` the grid of GAM values (mmol/gDW).

    Returns
    -------
    (fit, per_regime)
        The fit over both regimes, and a table with the NGAM each regime's maintenance
        coefficient implies, the chemostats it contributes and its median uptake error at the
        fitted GAM.
    """
    model = load_yeast_yaml() if model is None else model
    chemostats = load_chemostat_data()
    models = regime_models(model)
    ngams = joint_ngam(models, load_retentostat_data())
    ngam = ngams["joint"]

    grid, ratios, weights, groups, names, regimes = None, [], [], [], [], []
    for oxygen, regime_model in models.items():
        data = chemostats[chemostats["oxygen"] == oxygen].reset_index(drop=True)
        weight = study_weights(data)
        _, grid, regime_ratios = fit_gam(
            regime_model, data, ngam, CONFIG, gams=gams, growth_col="D",
            uptake_col="glucose_uptake", weights=weight,
            condition_setup=set_chemostat_protein,
        )
        ratios.append(regime_ratios)
        weights.append(weight)
        # Resampled together: the rows of one study in one regime.
        groups.append(data["reference"].to_numpy() + oxygen)
        names.append(data["study"].to_numpy())
        regimes += [oxygen] * len(data)

    ratios = np.concatenate(ratios, axis=1)
    weights = np.concatenate(weights)
    groups = np.concatenate(groups)
    names = np.concatenate(names)
    regimes = np.array(regimes)
    loss = (huber_loss(ratios) * weights[None, :]).sum(axis=1) / weights.sum()
    gam = float(grid[int(np.argmin(loss))])
    low, high = bootstrap_gam(grid, ratios, groups, weights, n=bootstrap)
    best = ratios[int(np.argmin(np.abs(grid - gam)))]
    result = MaintenanceFit(
        ngam=ngam, gam=gam, gam_p16=low, gam_p84=high,
        units=ratios.shape[1], studies=len(set(names)),
        median_error=float(np.median(np.abs(np.exp(best) - 1.0))),
    )
    per_regime = pd.DataFrame([
        {"oxygen": oxygen, "ngam_of_regime": ngams[oxygen],
         "units": int((regimes == oxygen).sum()),
         "studies": len(set(names[regimes == oxygen])),
         "median_error": float(np.median(np.abs(np.exp(best[regimes == oxygen]) - 1.0)))}
        for oxygen in models
    ])
    return result, per_regime


def write_fit(result: MaintenanceFit, per_regime: pd.DataFrame, path=FIT_FILE) -> None:
    """Write the fit, one row, to a tab-separated file, with the NGAM and the uptake error of
    each oxygen regime beside it."""
    row = asdict(result)
    for _, regime in per_regime.iterrows():
        row[f"ngam_{regime['oxygen']}"] = regime["ngam_of_regime"]
        row[f"median_error_{regime['oxygen']}"] = regime["median_error"]
    pd.DataFrame([row]).round(3).to_csv(path, sep="\t", index=False)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=["fit"])
    parser.add_argument("--bootstrap", type=int, default=400)
    parser.add_argument("--write", action="store_true",
                        help=f"write the result to {FIT_FILE.name}")
    args = parser.parse_args(argv)
    result, per_regime = fit(bootstrap=args.bootstrap)
    print(f"NGAM {result.ngam:.3f}  GAM {result.gam:.2f} "
          f"({result.gam_p16:.1f}-{result.gam_p84:.1f})  {result.units} units, "
          f"{result.studies} studies, median error {result.median_error * 100:.1f}%")
    for _, regime in per_regime.iterrows():
        print(f"  {regime['oxygen']:9s} {regime['units']:3d} units, "
              f"{regime['studies']:2d} studies, median error "
              f"{regime['median_error'] * 100:.1f}%, NGAM of this regime alone "
              f"{regime['ngam_of_regime']:.3f}")
    if args.write:
        write_fit(result, per_regime)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
