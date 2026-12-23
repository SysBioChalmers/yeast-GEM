"""yeastgem — Python interface to the yeast-GEM consensus model.

Python-side counterpart to the MATLAB functions under
[code/](../).
"""
from __future__ import annotations

import importlib

# Submodules and names are imported when first used, so that
# ``import yeastgem.conditions`` does not import raven-toolbox (``yeastgem.io``
# and the modules built on it do).
_SUBMODULES = (
    "annotate", "biomass", "conditions", "config", "io", "model_tests", "paths",
)
_ATTRIBUTES = {
    "annotate_gem": "annotate",
    "derive_annotation_tsvs": "annotate",
    "YeastConfig": "config",
    "load_config": "config",
    "MODEL_PATH": "io",
    "REPO_PATH": "io",
    "YAML_PATH": "io",
    "load_yeast_yaml": "io",
    "save_yeast_yaml": "io",
}


def __getattr__(name: str):
    if name in _SUBMODULES:
        return importlib.import_module(f"yeastgem.{name}")
    if name in _ATTRIBUTES:
        value = getattr(importlib.import_module(f"yeastgem.{_ATTRIBUTES[name]}"), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module 'yeastgem' has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted({*globals(), *_SUBMODULES, *_ATTRIBUTES})


__all__ = [
    "MODEL_PATH",
    "REPO_PATH",
    "YAML_PATH",
    "YeastConfig",
    "annotate",
    "annotate_gem",
    "biomass",
    "conditions",
    "derive_annotation_tsvs",
    "load_config",
    "load_yeast_yaml",
    "model_tests",
    "save_yeast_yaml",
]

__version__ = "0.0.1.dev0"
