# yeastgem — Python interface to yeast-GEM

Python counterpart to the MATLAB code under [../](..). Builds on
[cobrapy](https://github.com/opencobra/cobrapy) and
[raven-toolbox](https://github.com/SysBioChalmers/raven-toolbox) — the
latter hosts the generic GEM utilities (model diffing, SBO term
assignment, biomass / curation engines) that `yeastgem` configures with
the yeast-specific data files under [../../data/](../../data/).

## Install (development)

```bash
pip install -e code/python/[dev]
```

The generic, organism-agnostic helpers live in
[raven-toolbox](https://github.com/SysBioChalmers/raven-python), which
is resolved from PyPI via the `raven-toolbox>=0.4.0` constraint in
[pyproject.toml](pyproject.toml).

## Quick start

```python
from yeastgem import load_yeast_yaml, save_yeast_yaml

model = load_yeast_yaml()
print(model.optimize().objective_value)        # → ~0.081 / h on the default media

# Make some changes …
save_yeast_yaml(model)                          # routine curation save
```

For a local `.xml`/`.txt`/`.xlsx`/`.mat` build (e.g. to test against a tool
that needs SBML), pass `formats`, as in `save_yeast_yaml(model, formats=("xml", "txt"))`.
Most curation never needs it, since routine PRs only change
`model/yeast-GEM.yml` and the annotation tsvs.

`yeastgem` auto-locates the repo root via the package install path,
the `YEAST_GEM_PATH` environment variable, or a legacy `.env` file —
in that order. No additional setup needed for the common case.

## API map

| Area | Module | Highlights |
|---|---|---|
| **I/O** | [`yeastgem.io`](yeastgem/io.py) | `load_yeast_yaml` (read the yml and merge the annotation tsvs) and `save_yeast_yaml` (apply the canonical state, check growth, write `model/yeast-GEM.yml`, and with `formats` the `.xml`, `.txt`, `.xlsx` and `.mat` files). |
| **Conditions** | [`yeastgem.conditions`](yeastgem/conditions.py) | `apply(model, name)` — minimal_Y6, anaerobic, glycine_nitrogen, nitrogen_limitation, carnitine, applied with `raven_toolbox.conditions.apply_condition`. Files under [`data/conditions/`](../../data/conditions/), shared with the MATLAB `applyYeastCondition` (RAVEN's `applyCondition`); both give identical models. The amino acid composition is not part of an environment: call `change_amino_acid_ratio` separately. |
| **Biomass** | [`yeastgem.biomass`](yeastgem/biomass.py) | `yeast_biomass_config` builds the `BiomassConfig` from [`data/yeastgem/config.yml`](../../data/yeastgem/config.yml) for the functions of `raven_toolbox.biomass` (`sum_biomass`, `scale_biomass`, `rescale_pseudoreaction`, `set_gam`), and `degree_of_reduction`. |
| **Annotations** | [`yeastgem.annotate`](yeastgem/annotate.py) | `annotate_gem` and `derive_annotation_tsvs`. The SBO terms (`add_sbo_terms`) and the free energy estimates (`load_delta_g`, `save_delta_g`) are those of `raven_toolbox.annotation`. |
| **Model tests** | [`yeastgem.model_tests`](yeastgem/model_tests/) | `growth` (Tobias 2013 chemostat R²), `essential_genes` (Stanford KO collection), `anaerobic_flux_predictions`, `plot_anaerobic`. |

## Layout

```
code/python/
  yeastgem/                # the package
    io.py                  # load_yeast_yaml + save_yeast_yaml
    config.py              # YeastConfig loader (data/yeastgem/config.yml)
    conditions.py          # apply(model, name)
    biomass.py             # BiomassConfig of yeast-GEM, degree of reduction
    model_tests/           # Tier-3 benchmarks (growth, essential genes, …)
  tests/                   # pytest suite (65 tests across the package)
    reference/             # MATLAB-produced fixtures (environments)
  pyproject.toml
```

## Running the tests

```bash
cd code/python
pytest -q
```

Tests load the real model once per session (~2 min) and exercise every
public function on it. ruff is the linter:

```bash
ruff check code/python
```

The CI workflow under
[`.github/workflows/python.yml`](../../.github/workflows/python.yml)
runs the same checks across Python 3.10 / 3.11 / 3.12, plus two
cross-language parity gates (level-1 SBML round-trip vs the committed
model, level-2 metric parity vs the committed reference values).

## Where work happens

Code under [`yeastgem/`](yeastgem/) is *only* yeast-specific
configuration and orchestration. Anything generic — model diff,
biomass scaling, curation, annotation — lives in
[raven-toolbox](https://github.com/SysBioChalmers/raven-toolbox).
