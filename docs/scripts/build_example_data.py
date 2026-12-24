"""Write the SBML file that the examples read to docs/data/yeast-GEM.xml.

`develop` holds no SBML file, so the examples workflow builds it from
model/yeast-GEM.yml, with the same export function as a release. run_examples.py copies the files of
docs/data into the folder in which it runs the examples. The file is not
committed.
"""

from __future__ import annotations

from pathlib import Path

from raven_toolbox.io import export_for_git
from yeastgem import load_yeast_yaml

DATA = Path(__file__).resolve().parent.parent / "data"

if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    export_for_git(load_yeast_yaml(), DATA, prefix="yeast-GEM", formats=("xml",), sub_dirs=False)
    print(DATA / "yeast-GEM.xml")
