# Python

The `yeastgem` package builds on cobrapy and on raven-toolbox. It is installed from the repository and is not on PyPI.

## Install

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
pip install -e yeast-GEM/code/python
```

The package finds the repository root from its install location, from the environment variable `YEAST_GEM_PATH`, or from a `.env` file in the root, in that order. Python 3.11 or later is required.

## Verify

```python
from yeastgem import load_yeast_yaml

model = load_yeast_yaml()
print(model.id)
```

## Use another tool

A release contains `model/yeast-GEM.xml`, which cobrapy reads without `yeastgem`:

```python
from cobra.io import read_sbml_model

model = read_sbml_model("model/yeast-GEM.xml")
```

The XML file is tracked on `main` and in releases. The `develop` branch holds the YAML source.

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The package cannot find the repository | It was installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| Loading takes about a minute | The YAML file is parsed and merged with the annotation tables | Keep the model object in the session |
