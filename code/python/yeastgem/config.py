"""Load the yeast-GEM biomass layout from data/yeastgem/config.yml."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import yaml

from yeastgem.io import REPO_PATH

_CONFIG_PATH = REPO_PATH / "data" / "yeastgem" / "config.yml"


@dataclass(frozen=True)
class BiomassComponentConfig:
    """One entry under ``biomass_components`` in config.yml."""

    name: str
    mass_strategy: str  # see raven_toolbox.biomass.config.MassStrategy
    metabolite_name: str | None = None
    scale_with: tuple[tuple[str, str], ...] = ()  # (pseudoreaction name, metabolite name)


@dataclass(frozen=True)
class YeastConfig:
    """Yeast-GEM identifiers and biomass layout consumed by generic algorithms.

    The YAML file is read by ``code/yeastConfig.m`` too, so MATLAB and
    Python share one definition.
    """

    biomass_rxn: str
    protein_rxn: str
    ngam_rxn: str
    proton_met: str
    pseudoreaction_names: dict[str, str]
    gam_cofactors: list[str]
    biomass_components: tuple[BiomassComponentConfig, ...]
    metabolite_mass: dict[str, float] = field(default_factory=dict)  # metabolite id -> g/mol


def load_config(path: Path | str | None = None) -> YeastConfig:
    """Load and return the canonical yeast IDs from config.yml."""
    path = Path(path) if path else _CONFIG_PATH
    with open(path) as f:
        data = yaml.safe_load(f)
    components = tuple(
        BiomassComponentConfig(
            name=c["name"],
            mass_strategy=c["mass_strategy"],
            metabolite_name=c.get("metabolite_name"),
            scale_with=tuple(
                (s["pseudoreaction_name"], s["metabolite_name"])
                for s in c.get("scale_with", [])
            ),
        )
        for c in data.get("biomass_components", [])
    )
    return YeastConfig(
        biomass_rxn=data["biomass_rxn"],
        protein_rxn=data["protein_rxn"],
        ngam_rxn=data["ngam_rxn"],
        proton_met=data["proton_met"],
        pseudoreaction_names=dict(data["pseudoreaction_names"]),
        gam_cofactors=list(data["gam_cofactors"]),
        biomass_components=components,
        metabolite_mass={m["id"]: float(m["mass"]) for m in data.get("metabolite_mass", [])},
    )
