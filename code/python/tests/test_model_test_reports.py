"""The figures and pages of the validation results, from synthetic results."""
import pandas as pd

from yeastgem.model_tests.anaerobic_flux import AnaerobicFluxResult
from yeastgem.model_tests.essential_genes import EssentialGeneResult
from yeastgem.model_tests.plot_anaerobic import AnaerobicExchangeResult
from yeastgem.model_tests.report import (
    write_anaerobic_report,
    write_essential_genes_report,
)


def test_essential_genes_report(tmp_path):
    result = EssentialGeneResult(
        accuracy=0.8, sensitivity=100.0, specificity=50.0, mcc=0.5,
        tp=["YAL001C", "YAL002W", "YAL003W"],
        tn=["YBR001C"],
        fp=["YBR002C"],
        fn=["YCR001W"],
    )
    write_essential_genes_report(
        result, {"YBR002C": "BYE1", "YCR001W": "HELLO1"}, tmp_path
    )
    page = (tmp_path / "essentialGenes.md").read_text(encoding="utf-8")
    assert (tmp_path / "essentialGenes.png").stat().st_size > 0
    assert "finds 1 of the 2 essential genes" in page
    assert "keeps 3 of the 4 viable genes viable" in page
    assert "| YBR002C | BYE1 |" in page
    assert "| YCR001W | HELLO1 |" in page


def test_anaerobic_report(tmp_path):
    flux = AnaerobicFluxResult(
        median_fold_error=1.2,
        mean_fold_error=1.3,
        fraction_within_two_fold=1.0,
        n_unpredicted=1,
        n_measurements=3,
        measurements=[
            ("r_0001", "10", "12", "1.200"),
            ("r_0002", "5", "4", "1.250"),
            ("r_0003", "2", "0", "no flux predicted"),
        ],
        points=[
            ("Study A", "r_0001", 10.0, 12.0),
            ("Study A", "r_0002", 5.0, 4.0),
            ("Study B", "r_0003", 2.0, 0.0),
        ],
        r2=0.99,
        mean_relative_error=0.2,
    )
    exchange = AnaerobicExchangeResult(
        mean_relative_error=0.05,
        max_relative_error=0.1,
        fraction_within_error=0.5,
        n_measurements=2,
        ammonium_exchange=1.0,
        atpase=1.0,
        ammonium_per_atpase=1.0,
        results=pd.DataFrame({
            "rxnName": ["ethanol exchange", "glycerol exchange"],
            "measured": [30.0, 4.0],
            "stdev": [2.0, 0.4],
            "predicted": [31.0, 4.5],
            "relativeError": [0.033, 0.125],
            "withinError": [True, False],
        }),
    )
    write_anaerobic_report(flux, exchange, {"r_0003": "some reaction"}, tmp_path)
    page = (tmp_path / "anaerobic_flux_predictions.md").read_text(encoding="utf-8")
    for name in ("anaerobic_flux_predictions.png", "anaerobic_products.png"):
        assert (tmp_path / name).stat().st_size > 0
    assert "2 of the 3 measurements are within a factor of two" in page
    assert "| r_0003 some reaction | 2 | 0 | no flux predicted |" in page
    assert "| ethanol | 30 ± 2 | 31 | yes |" in page
