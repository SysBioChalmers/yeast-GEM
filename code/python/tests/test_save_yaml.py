"""Tests for ``save_yeast_yaml``."""
from __future__ import annotations

import cobra
import pytest
from raven_toolbox.io import read_yaml_model

from yeastgem import io as yio
from yeastgem import save_yeast_yaml


def test_save_yeast_yaml_writes_yml(model, isolated_paths):
    save_yeast_yaml(model.copy())
    assert yio.YAML_PATH.exists()


def test_save_yeast_yaml_does_not_write_binaries(model, isolated_paths):
    """Without ``formats``, save_yeast_yaml writes only the yml."""
    save_yeast_yaml(model.copy())
    assert not yio.MODEL_PATH.exists()


def test_save_yeast_yaml_never_ships_delta_g(model, isolated_paths):
    """ΔG is an estimated, not curator-verified value: it must never
    appear in the written yml, even if the caller's model happens to
    carry it."""
    mutated = model.copy()
    met = mutated.metabolites[0]
    met.notes = {**met.notes, "deltaG": "-343.18"}

    save_yeast_yaml(mutated)

    written = read_yaml_model(str(yio.YAML_PATH))
    assert not any("deltaG" in m.notes for m in written.metabolites)
    # save_yeast_yaml must not have stripped the caller's own model.
    assert any("deltaG" in m.notes for m in mutated.metabolites)


def test_save_yeast_yaml_applies_canonical_state(model, isolated_paths):
    """After save, the model must have minimal_Y6 bounds + SBO annotations."""
    mutated = model.copy()
    save_yeast_yaml(mutated)
    # Bicarbonate exchange should be blocked (minimal_Y6).
    bicarb = mutated.reactions.get_by_id("r_1663")
    assert bicarb.lower_bound == 0 and bicarb.upper_bound == 0
    for rxn in mutated.reactions:
        assert rxn.annotation.get("sbo")


def test_save_yeast_yaml_strips_tsv_annotation_from_written_yml(model, isolated_paths):
    """model/yeast-GEM.yml must not re-embed the cross-reference
    annotation that lives in the tsvs (yeast-GEM#379) -- but save_yeast_yaml
    must leave the caller's own in-memory model untouched, since it only
    strips a copy before writing."""
    mutated = model.copy()
    assert any("metanetx.chemical" in m.annotation for m in mutated.metabolites)

    save_yeast_yaml(mutated)

    assert any("metanetx.chemical" in m.annotation for m in mutated.metabolites), \
        "save_yeast_yaml must not strip the caller's own model"

    written = read_yaml_model(str(yio.YAML_PATH))
    assert not any("metanetx.chemical" in m.annotation for m in written.metabolites), \
        "the written yml must not re-embed tsv-sourced annotation"


def test_save_yeast_yaml_returns_model(model, isolated_paths):
    mutated = model.copy()
    returned = save_yeast_yaml(mutated)
    assert returned is mutated


def test_save_yeast_yaml_derive_tsvs_off_by_default(model, isolated_paths):
    """derive_tsvs defaults to False: a curator's hand-edited tsv must
    never be silently overwritten."""
    reactions_tsv = yio.YAML_PATH.parent / "reactions.tsv"
    header = "id\tname\tbigg.reaction\tec-code\tkegg.pathway\tkegg.reaction\tmetanetx.reaction"
    sentinel = f"{header}\nSENTINEL\n"
    reactions_tsv.write_text(sentinel, encoding="utf-8")

    save_yeast_yaml(model.copy())

    assert reactions_tsv.read_text(encoding="utf-8") == sentinel


def test_save_yeast_yaml_derive_tsvs_writes_programmatic_annotation(model, isolated_paths):
    """A cross-reference added programmatically (not via a tsv edit) must
    survive a derive_tsvs=True save -- the gap deriveAnnotationTsvs closes."""
    mutated = model.copy()
    met = mutated.metabolites[0]
    # Reassign a new dict rather than mutating met.annotation in place:
    # cobra.Model.copy() does not deep-copy per-entity annotation dicts,
    # so an in-place edit here would also alter the session-scoped model
    # fixture's own metabolite, leaking into later tests.
    met.annotation = {**met.annotation, "chebi": "CHEBI:99999999"}

    save_yeast_yaml(mutated, derive_tsvs=True)

    written = (yio.YAML_PATH.parent / "metabolites.tsv").read_text(encoding="utf-8")
    row = next(line for line in written.splitlines() if line.startswith(f"{met.id}\t"))
    assert "CHEBI:99999999" in row


def test_save_yeast_yaml_formats_writes_xml_and_txt(model, isolated_paths):
    save_yeast_yaml(model.copy(), formats=("xml", "txt"))
    folder = yio.MODEL_PATH.parent
    assert yio.YAML_PATH.exists()
    assert yio.MODEL_PATH.stat().st_size > 1_000_000
    assert (folder / "yeast-GEM.txt").exists()
    assert not (folder / "yeast-GEM.xlsx").exists()


def test_save_yeast_yaml_formats_xml_only(model, isolated_paths):
    save_yeast_yaml(model.copy(), formats=("xml",))
    assert yio.MODEL_PATH.exists()
    assert not (yio.MODEL_PATH.parent / "yeast-GEM.txt").exists()


def test_save_yeast_yaml_rejects_unknown_formats(model, isolated_paths):
    with pytest.raises(ValueError, match="json"):
        save_yeast_yaml(model.copy(), formats=("json",))
    assert not yio.YAML_PATH.exists()


def test_save_yeast_yaml_formats_write_xlsx_and_mat(model, isolated_paths):
    """The .mat struct is named 'model', as in every release that RAVEN's
    exportForGit wrote."""
    import scipy.io

    save_yeast_yaml(model.copy(), formats=("xlsx", "mat"))
    folder = yio.MODEL_PATH.parent
    assert (folder / "yeast-GEM.xlsx").stat().st_size > 100_000
    assert [name for name, _, _ in scipy.io.whosmat(folder / "yeast-GEM.mat")] == ["model"]
    assert not yio.MODEL_PATH.exists()


def test_save_yeast_yaml_formats_never_ship_delta_g(model, isolated_paths):
    mutated = model.copy()
    met = mutated.metabolites[0]
    met.notes = {**met.notes, "deltaG": "-343.18"}

    save_yeast_yaml(mutated, formats=("xml",))

    reloaded = cobra.io.read_sbml_model(str(yio.MODEL_PATH))
    assert not any("deltaG" in m.notes for m in reloaded.metabolites)
    assert any("deltaG" in m.notes for m in mutated.metabolites)
