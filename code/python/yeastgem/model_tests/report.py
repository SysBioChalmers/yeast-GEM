"""Figures and short reports for the validation checks.

Each ``write_*`` function takes the result of a check and writes a figure and
a markdown page into a directory, by default ``data/testResults``. The pages
state what the figure shows and list the entries behind the numbers, so the
results can be read without the code: in the repository, in the comment on a
pull request and on the documentation site.
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

import numpy as np

from yeastgem.io import REPO_PATH
from yeastgem.model_tests.anaerobic_flux import AnaerobicFluxResult
from yeastgem.model_tests.essential_genes import EssentialGeneResult
from yeastgem.model_tests.plot_anaerobic import AnaerobicExchangeResult

_DEFAULT_DIR = REPO_PATH / "data" / "testResults"

# The tables list at most this many entries; the complete lists are in the
# tab-separated files next to them.
_TABLE_ROWS = 15


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _out(out_dir: Path | None) -> Path:
    path = Path(out_dir) if out_dir is not None else _DEFAULT_DIR
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_essential_genes_report(
    result: EssentialGeneResult,
    gene_names: Mapping[str, str] | None = None,
    out_dir: Path | None = None,
) -> None:
    """Write ``essentialGenes.png`` and ``essentialGenes.md``.

    The figure is the confusion matrix of the model against the deletion
    collection, with the share of each row beside the count. The page lists the
    genes that the model gets wrong, with their names.
    """
    out = _out(out_dir)
    names = gene_names or {}
    n_ess_ok, n_ess_missed = len(result.tn), len(result.fp)
    n_via_ok, n_via_wrong = len(result.tp), len(result.fn)
    n_ess = n_ess_ok + n_ess_missed
    n_via = n_via_ok + n_via_wrong

    plt = _pyplot()
    counts = np.array([[n_ess_ok, n_ess_missed], [n_via_wrong, n_via_ok]])
    rows = np.array([max(n_ess, 1), max(n_via, 1)])
    share = counts / rows[:, None]
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.imshow(share, cmap="Blues", vmin=0, vmax=1.4)
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f"{counts[i, j]}\n{share[i, j]:.0%} of row",
                    ha="center", va="center", fontsize=12,
                    color="white" if share[i, j] > 0.6 else "black")
    ax.set_xticks([0, 1], ["Model: essential", "Model: viable"])
    ax.set_yticks([0, 1], [f"Collection: essential ({n_ess})",
                           f"Collection: viable ({n_via})"])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "essentialGenes.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    def table(genes: list[str]) -> str:
        shown = genes[:_TABLE_ROWS]
        lines = ["| Gene | Name |", "| --- | --- |"]
        lines += [f"| {g} | {names.get(g, '')} |" for g in shown]
        if len(genes) > len(shown):
            lines.append(f"| ... | {len(genes) - len(shown)} more in essentialGenes.tsv |")
        return "\n".join(lines)

    found = n_ess_ok / n_ess if n_ess else 0.0
    kept = n_via_ok / n_via if n_via else 0.0
    (out / "essentialGenes.md").write_text(
        "## Gene essentiality\n\n"
        f"The model finds {n_ess_ok} of the {n_ess} essential genes of the "
        f"Stanford deletion collection ({found:.0%}) and keeps {n_via_ok} of "
        f"the {n_via} viable genes viable ({kept:.0%}). The accuracy over all "
        f"{n_ess + n_via} genes is {result.accuracy:.3f}, which is high "
        "because most genes are viable; the first percentage is the one that "
        "shows how many essential genes the model misses.\n\n"
        "![Confusion matrix of gene essentiality](essentialGenes.png)\n\n"
        f"### Essential in the collection, viable in the model ({n_ess_missed})\n\n"
        "Single-gene deletions that the model survives and the cells do not.\n\n"
        f"{table(result.fp)}\n\n"
        f"### Viable in the collection, essential in the model ({n_via_wrong})\n\n"
        "Single-gene deletions that the cells survive and the model does not.\n\n"
        f"{table(result.fn)}\n\n"
        "The call for every gene is in [essentialGenes.tsv](essentialGenes.tsv).\n",
        encoding="utf-8",
    )


def write_anaerobic_report(
    flux: AnaerobicFluxResult,
    exchange: AnaerobicExchangeResult,
    reaction_names: Mapping[str, str] | None = None,
    out_dir: Path | None = None,
) -> None:
    """Write the anaerobic figures and ``anaerobic_flux_predictions.md``.

    ``anaerobic_flux_predictions.png`` plots predicted against measured
    intracellular fluxes on logarithmic axes, with the two-fold range shaded,
    because the fluxes span three orders of magnitude and the fold error is
    the measure the check reports. ``anaerobic_products.png`` shows the
    exchange rates of the products against the measurements.
    """
    out = _out(out_dir)
    names = reaction_names or {}
    plt = _pyplot()

    # --- intracellular fluxes -------------------------------------------
    points = flux.points
    floor = 0.05
    fig, ax = plt.subplots(figsize=(6, 5.4))
    top = max([p[2] for p in points] + [p[3] for p in points] + [1]) * 1.5
    xs = np.array([floor, top])
    ax.fill_between(xs, xs / 2, xs * 2, color="0.9", label="within two-fold")
    ax.plot(xs, xs, "--", color="0.25", linewidth=1)
    studies = list(dict.fromkeys(p[0] for p in points))
    cmap = plt.get_cmap("tab10")
    for k, study in enumerate(studies):
        sel = [p for p in points if p[0] == study]
        measured = np.array([max(p[2], floor) for p in sel])
        predicted = np.array([p[3] for p in sel])
        none = predicted <= 1e-9
        predicted = np.where(none, floor, predicted)
        ax.scatter(measured[~none], predicted[~none], marker="^", s=40,
                   color=cmap(k % 10), edgecolor="k", linewidth=0.5, label=study)
        if none.any():
            ax.scatter(measured[none], predicted[none], marker="^", s=40,
                       facecolor="none", edgecolor=cmap(k % 10), linewidth=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(floor, top)
    ax.set_ylim(floor, top)
    ax.set_xlabel("Measured flux, 100 · v / v(glucose)")
    ax.set_ylabel("Predicted flux, 100 · v / v(glucose)")
    n_comparable = flux.n_measurements - flux.n_unpredicted
    n_within = round(flux.fraction_within_two_fold * n_comparable)
    ax.text(0.97, 0.03,
            f"median fold error {flux.median_fold_error:.2f}\n"
            f"{n_within} of {flux.n_measurements} within two-fold\n"
            f"{flux.n_unpredicted} without a comparable prediction "
            "(open markers at the lower edge)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "anaerobic_flux_predictions.png", dpi=150,
                bbox_inches="tight")
    plt.close(fig)

    # --- exchange rates of the products ---------------------------------
    res = exchange.results
    measured = res["measured"].to_numpy()
    x = np.arange(len(res))
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(x - 0.2, measured / measured, 0.4, color="0.7", label="Measured")
    ax.errorbar(x - 0.2, measured / measured,
                yerr=res["stdev"].to_numpy() / measured, fmt="none",
                color="black", capsize=3)
    ax.bar(x + 0.2, res["predicted"].to_numpy() / measured, 0.4,
           color="tab:blue", label="Predicted")
    ax.axhline(1, color="0.25", linewidth=0.8)
    ax.set_xticks(x, [str(n).replace(" exchange", "") for n in res["rxnName"]],
                  rotation=30, ha="right")
    ax.set_ylabel("Rate relative to the measured rate")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "anaerobic_products.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # --- page -----------------------------------------------------------
    def reaction(rxn: str) -> str:
        return f"{rxn} {names[rxn]}" if rxn in names else rxn

    comparable = [r for r in flux.measurements if r[3].replace(".", "", 1).isdigit()]
    comparable.sort(key=lambda r: -float(r[3]))
    unpredicted = [r for r in flux.measurements if r not in comparable]
    worst = ["| Reaction | Measured | Predicted | Fold error |",
             "| --- | ---: | ---: | ---: |"]
    worst += [f"| {reaction(r[0])} | {r[1]} | {r[2]} | {r[3]} |"
              for r in comparable[:_TABLE_ROWS]]
    missed = ["| Reaction | Measured | Predicted | Reason |",
              "| --- | ---: | ---: | --- |"]
    missed += [f"| {reaction(r[0])} | {r[1]} | {r[2]} | {r[3]} |"
               for r in unpredicted]
    rates = ["| Product | Measured (mmol/gDW/h) | Predicted | Within the error |",
             "| --- | ---: | ---: | --- |"]
    for _, row in res.iterrows():
        rates.append(
            f"| {str(row['rxnName']).replace(' exchange', '')} | "
            f"{row['measured']:.3g} ± {row['stdev']:.2g} | "
            f"{row['predicted']:.3g} | {'yes' if row['withinError'] else 'no'} |")

    (out / "anaerobic_flux_predictions.md").write_text(
        "## Anaerobic flux predictions\n\n"
        "### Intracellular fluxes\n\n"
        "The glucose uptake rate is fixed to the rate of each experiment and the "
        "fluxes are predicted with parsimonious flux balance analysis. A flux is "
        "expressed as 100 · v / v(glucose), so a flux of 20 is a fifth of the "
        "glucose uptake. "
        f"The typical prediction is {flux.median_fold_error:.2f} times the "
        f"measured flux, in either direction, and {n_within} of the "
        f"{flux.n_measurements} measurements are within a factor of two.\n\n"
        "![Predicted and measured anaerobic fluxes](anaerobic_flux_predictions.png)\n\n"
        f"The largest fold errors:\n\n" + "\n".join(worst) + "\n\n"
        f"Measurements without a comparable prediction ({len(unpredicted)}):\n\n"
        + "\n".join(missed) + "\n\n"
        "### Exchange rates of the products\n\n"
        f"At the measured glucose uptake rate the model predicts the exchange "
        f"rates of growth and of the fermentation products. The mean relative "
        f"error is {exchange.mean_relative_error:.1%}, and "
        f"{exchange.fraction_within_error:.0%} of the predictions are within "
        "the standard deviation of the measurement. The flux of ammonium uptake "
        f"is {exchange.ammonium_per_atpase:.2f} times the flux of the plasma "
        "membrane ATPase, against a measured ratio close to 1.\n\n"
        "![Predicted and measured anaerobic product rates](anaerobic_products.png)\n\n"
        + "\n".join(rates) + "\n",
        encoding="utf-8",
    )
