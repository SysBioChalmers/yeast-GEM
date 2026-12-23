# Reference fixtures

This folder holds MATLAB-produced fixtures that the Python tests compare against.

## Environments: MATLAB and Python give the same changes

Environments (`data/conditions/*.yml`) are applied by `applyYeastCondition`
in MATLAB and `yeastgem.conditions.apply` in Python, two independent
readers of the same files. [`dumpEnvironments.m`](dumpEnvironments.m)
writes, per environment, the bounds and stoichiometric coefficients that
`applyYeastCondition` changes to [`environments/`](environments). The test
[`test_environments_match_matlab.py`](../test_environments_match_matlab.py)
requires that `yeastgem.conditions.apply` makes the same changes (bounds
identical, coefficients within 1e-9), so the pull-request CI checks the
agreement without MATLAB. After a change in `data/conditions`, regenerate the
files with MATLAB and commit them:

```bash
matlab -batch "addpath('code'); addpath('code/python/tests/reference'); dumpEnvironments"
```

The reading and checking of the environment files is done by RAVEN's `applyCondition`, which has its
own tests.
