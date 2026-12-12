# MATLAB

The functions in the `code` folder of the repository need the RAVEN Toolbox. The COBRA Toolbox reads the SBML file but does not run these functions.

## Requirements

| Task | Needs |
| --- | --- |
| Load `model/yeast-GEM.xml` (releases) | RAVEN 2.8.3 or later (`importModel`), or the COBRA Toolbox (`readCbModel`) |
| Load or save `model/yeast-GEM.yml` (`loadYeastYaml`, `saveYeastYaml`) | RAVEN 3.0.0b3 or later, a pre-release from the [RAVEN repository of CompMetEng](https://github.com/CompMetEng/RAVEN/releases) |
| Apply an environment (`applyYeastCondition`) | No other toolbox |

## Install

1. Clone the repository with `git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git`, or download a release.
2. Install RAVEN as described in the [RAVEN documentation](https://raven-docs.readthedocs.io/en/latest/installation/raven.html), and run `checkInstallation` to confirm that RAVEN and its solver work.
3. Run `setupYeastGEM` in the `yeast-GEM` folder. It adds the `code` folder and its function subfolders to the path and checks that RAVEN is found. `setupYeastGEM(true)` also saves the path for later MATLAB sessions.

## Verify

```matlab
model = loadYeastYaml();
disp(model.id)
```

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| `readYAMLmodel` is undefined, or the YAML does not read | RAVEN 2.x is on the path | Install RAVEN 3.0.0b3 or later, or load the SBML file of a release |
| `loadYeastModel` warns that it is deprecated | The function is a shim | Call `loadYeastYaml` |
