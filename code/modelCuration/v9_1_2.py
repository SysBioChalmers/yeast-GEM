"""Curations applied on top of yeast-GEM release 9.1.1, towards release 9.1.2.

The script starts from the current content of model/yeast-GEM.yml, which
includes the curations merged after release 9.1.1.

Curations in this release:
  - Proton leaks r_1824 and r_2129 are blocked by default (Issue #418)

Run from the repository root: python code/modelCuration/v9_1_2.py
"""
from yeastgem.io import load_yeast_yaml, save_yeast_yaml

model = load_yeast_yaml()

# ---------------------------------------------------------------------------
# Block the proton leaks (Issue #418)
#
# r_2129 (H+[c] => H+[m]) and r_1824 (H+[e] => H+[c]) have no gene
# association and are unbounded between 0 and 1000. Both are free proton
# leaks: resolving them would cost ATP, but the model returns the protons
# without it, which in enzyme-constrained models allows oxygen to be
# absorbed without producing ATP. Neither carries flux in the benchmark
# conditions. Both are disabled by default (LB=UB=0); the upper bound can be
# set to 1000 to simulate a proton leak.
for rxn_id in ("r_1824", "r_2129"):
    rxn = model.reactions.get_by_id(rxn_id)
    rxn.bounds = (0.0, 0.0)
    rxn.notes["note"] = (
        "Blocked by default (LB=UB=0), as a free proton leak would otherwise "
        "bypass the ATP cost of restoring the gradient. Set UB to 1000 to "
        "simulate a proton leak"
    )

# ---------------------------------------------------------------------------
save_yeast_yaml(model)
