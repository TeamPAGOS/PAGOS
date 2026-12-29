"""The data of each gas in gases.json, as Python objects."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

from pagos.constants import ABUNDANCES, MOLAR_MASSES, MOLAR_VOLUMES, gases_info
from pagos.units import PAGOSQuantity, pQ

# Both classes are read-only (frozen): PAGOS caches the coefficients the first time they
# are used, so a later change to them could have no effect.


@dataclass(frozen=True)
class CalcMethod:
    """One published way to calculate a property (e.g. the Schmidt number) of a gas."""

    form: str  # name of the equation, see SOLUBILITY_FORMS and SCHMIDT_FORMS in gas.py
    coeffs: Mapping[str, float]  # plain numbers: their units belong to the form
    source: str  # where the coefficients come from
    note: str | None = None


@dataclass(frozen=True)
class Gas:
    """The data of one gas. The first solubility and the first Schmidt number method are
    the ones PAGOS uses."""

    name: str
    molar_mass: PAGOSQuantity
    molar_volume: PAGOSQuantity
    abundance: PAGOSQuantity
    solubility: tuple[CalcMethod, ...]
    schmidt: tuple[CalcMethod, ...]
    ice_fractionation: PAGOSQuantity | None  # None: PAGOS has no value for this gas
    ice_fractionation_source: str | None

    @property
    def sources(self) -> dict[str, list[str]]:
        """The sources of the gas's data, by property, in the order of the methods."""
        sources = {
            "solubility": [method.source for method in self.solubility],
            "schmidt": [method.source for method in self.schmidt],
        }
        if self.ice_fractionation_source is not None:
            sources["ice_fractionation"] = [self.ice_fractionation_source]
        return sources


def read_methods(entries: list[dict]) -> tuple[CalcMethod, ...]:
    # the CalcMethods of one list in gases.json, e.g. that of "schmidt"
    return tuple(
        CalcMethod(
            form=entry["form"],
            coeffs=MappingProxyType(entry["coeffs"]),  # a read-only dictionary
            source=entry["source"],
            note=entry.get("note"),
        )
        for entry in entries
    )


def read_gas(info: dict) -> Gas:
    # the Gas of one block in gases.json
    name = info["name"]
    ice = info.get("ice_fractionation")
    return Gas(
        name=name,
        molar_mass=MOLAR_MASSES[name],
        molar_volume=MOLAR_VOLUMES[name],
        abundance=ABUNDANCES[name],
        solubility=read_methods(info.get("solubility", [])),
        schmidt=read_methods(info.get("schmidt", [])),
        ice_fractionation=pQ(ice["value"], "dimensionless") if ice else None,
        ice_fractionation_source=ice["source"] if ice else None,
    )


GASES = {name: read_gas(info) for name, info in gases_info.items()}
