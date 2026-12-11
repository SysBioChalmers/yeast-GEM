# Installation

The model is a set of files, so any software that reads SBML or the RAVEN YAML format can use it. The MATLAB functions and the Python package are needed to load the YAML source, apply environments and curate the model.

Clone the repository, or download a release:

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
```

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

The functions in the `code` folder need the RAVEN Toolbox. The COBRA Toolbox reads the SBML file but does not run these functions.

| Task | Needs |
| --- | --- |
| Load `model/yeast-GEM.xml` (releases) | RAVEN 2.8.3 or later (`importModel`), or the COBRA Toolbox (`readCbModel`) |
| Load or save `model/yeast-GEM.yml` (`loadYeastYaml`, `saveYeastYaml`) | RAVEN 3.0.0b3 or later, a pre-release from the [RAVEN repository of CompMetEng](https://github.com/CompMetEng/RAVEN/releases) |
| Apply an environment (`applyEnvironment`) | No other toolbox |

Install RAVEN, run `checkInstallation` to confirm that RAVEN and its solver work, and add the `code` folder to the path:

```matlab
addpath(fullfile('yeast-GEM', 'code'))
model = loadYeastYaml();
disp(model.id)
```

| Problem | Possible reason | Solution |
| --- | --- | --- |
| `readYAMLmodel` is undefined, or the YAML does not read | RAVEN 2.x is on the path | Install RAVEN 3.0.0b3 or later, or load the SBML file of a release |
| `loadYeastModel` warns that it is deprecated | The function is a shim | Call `loadYeastYaml` |
:::
:::{tab-item} 🐍 Python
:sync: python

The `yeastgem` package builds on cobrapy and on raven-toolbox, and needs Python 3.11 or later. It is installed from the repository and is not on PyPI.

```bash
pip install -e yeast-GEM/code/python
```

The package finds the repository root from its install location, from the environment variable `YEAST_GEM_PATH`, or from a `.env` file in the root, in that order.

```python
from yeastgem import load_yeast_yaml

model = load_yeast_yaml()
print(model.id)
```

A release contains `model/yeast-GEM.xml`, which cobrapy reads without `yeastgem`. The XML file is tracked on `main` and in releases, and the `develop` branch holds the YAML source.

```python
from cobra.io import read_sbml_model

model = read_sbml_model("model/yeast-GEM.xml")
```

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The package cannot find the repository | It was installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| Loading takes about a minute | The YAML file is parsed and merged with the annotation tables | Keep the model object in the session |
:::
::::

## Choosing a solver

Flux balance analysis needs a linear-programming solver.

| Solver | Licence | Note |
| --- | --- | --- |
| GLPK | Open source | Installed with cobrapy and bundled with RAVEN; sufficient for the examples on this site |
| Gurobi | Free academic | Faster on large problems |
