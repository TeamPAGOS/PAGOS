"""The data of each gas in gases.json, as Python objects."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

from pagos.constants import ABUNDANCES, MOLAR_MASSES, MOLAR_VOLUMES, gases_info
from pagos.exceptions import UnknownGasError
from pagos.units import PAGOSQuantity, pQ

# These classes are read-only (frozen): PAGOS caches the coefficients the first time they
# are used, so a later change to them could have no effect.


@dataclass(frozen=True)
class CalcMethod:
    """One published way to calculate a property (e.g. the Schmidt number) of a gas."""

    # name of the equation, see SOLUBILITY_FORMS and SCHMIDT_FORMS in gas.py, or of the
    # user's function given to add_gas (which has no coeffs, and maybe no source)
    form: str
    coeffs: Mapping[str, float]  # plain numbers: their units belong to the form
    source: str | None  # where the coefficients come from
    note: str | None = None


@dataclass(frozen=True)
class Constant:
    """One published value of a property that is a single number."""

    value: PAGOSQuantity
    source: str  # where the value comes from
    note: str | None = None


@dataclass(frozen=True)
class Gas:
    """The data of one gas. Of each property with several methods or values, PAGOS uses
    the first."""

    name: str
    molar_mass: PAGOSQuantity
    molar_volume: PAGOSQuantity
    abundance: PAGOSQuantity
    solubility: tuple[CalcMethod, ...]
    schmidt: tuple[CalcMethod, ...]
    ice_fractionation: tuple[Constant, ...]  # empty: PAGOS has no value for this gas

    @property
    def sources(self) -> dict[str, list[str | None]]:
        """The sources of the gas's data, by property, in the order of the methods or
        values. Properties without data are left out."""
        properties = {
            "solubility": self.solubility,
            "schmidt": self.schmidt,
            "ice_fractionation": self.ice_fractionation,
        }
        return {
            name: [entry.source for entry in entries]
            for name, entries in properties.items()
            if entries
        }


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


def read_constants(entries: list[dict], units: str) -> tuple[Constant, ...]:
    # the Constants of one list in gases.json, e.g. that of "ice_fractionation"
    return tuple(
        Constant(
            value=pQ(entry["value"], units),
            source=entry["source"],
            note=entry.get("note"),
        )
        for entry in entries
    )


def read_gas(info: dict) -> Gas:
    # the Gas of one block in gases.json
    name = info["name"]
    return Gas(
        name=name,
        molar_mass=MOLAR_MASSES[name],
        molar_volume=MOLAR_VOLUMES[name],
        abundance=ABUNDANCES[name],
        solubility=read_methods(info.get("solubility", [])),
        schmidt=read_methods(info.get("schmidt", [])),
        ice_fractionation=read_constants(
            info.get("ice_fractionation", []), "dimensionless"
        ),
    )


class GasDict(dict):
    # {name of the gas: Gas}, with a clear error for a gas that is not in it
    def __missing__(self, gas):
        raise UnknownGasError(gas, self)


GASES = GasDict({name: read_gas(info) for name, info in gases_info.items()})
