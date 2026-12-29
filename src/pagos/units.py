from __future__ import annotations

import json
from pathlib import Path
from dataclasses import dataclass
from math import isnan
from typing import TypeAlias

import pint
import pint.facets.plain.registry as _pint_registry
from pint import UnitRegistry
from pint.facets.plain.definitions import ScaleConverter, UnitDefinition
from pint.util import UnitsContainer, to_units_container
from sympy import Expr, Symbol, sympify

from pagos._constants import (
    _MOLAR_MASSES_G_G_PER_MOL_G,
    _MOLAR_VOLUMES_CCSTP_G_PER_MOL_G,
    m_mol,
    v_mol,
)

# gases json file
with open(
    Path(__file__).parent / "assets" / "gas" / "gases.json", "r", encoding="utf-8"
) as gases_file:
    gases_info = json.load(gases_file)["gases"]


# Converter
@dataclass(frozen=True)
class GenericPAGOSConverter(ScaleConverter):
    scale: Symbol


def initialise_PAGOS_units(ureg: UnitRegistry):
    ureg.define("mole_gas = [amount_gas] = mol_gas = mol_g = mole_g")
    ureg.define(
        UnitDefinition(
            "gram_gas",
            "g_gas",
            ("g_g", "gram_g"),
            GenericPAGOSConverter(scale=1 / m_mol),
            UnitsContainer({"mol_gas": 1}),
        )
    )
    ureg.define(
        UnitDefinition(
            "cubic_centimeter_STP_gas",
            "ccSTP_gas",
            (
                "ccSTP_g",
                "cubic_centimeter_STP_g",
                "cc_STP_gas",
                "cc_STP_g",
                "cm3STP_gas",
                "cm3STP_g",
                "cm3_STP_gas",
                "cm3_STP_g",
            ),
            GenericPAGOSConverter(scale=1 / v_mol),
            UnitsContainer({"mol_gas": 1}),
        )
    )


# The gases whose units (e.g. mol_He, g_He, ccSTP_He) are defined, see define_gas_units
gas_names = []


def define_gas_units(
    ureg: UnitRegistry, name: str, molar_mass: float, molar_volume: float
):
    """Defines the units of the amount of one gas.

    Args:
        name (str): name of the gas
        molar_mass (float): in g/mol
        molar_volume (float): in ccSTP/mol
    """
    if name in gas_names:
        # Pint cannot change units properly: some conversions keep the old values
        if (molar_mass, molar_volume) != (
            _MOLAR_MASSES_G_G_PER_MOL_G[name],
            _MOLAR_VOLUMES_CCSTP_G_PER_MOL_G[name],
        ):
            raise ValueError(
                f"the units of {name} are already defined with another molar mass or "
                "molar volume. Restart Python to change them."
            )
        return
    # The reference units are moles of the gas
    ureg.define(f"mole_{name} = [amount_{name}] = mol_{name}")
    ureg.define(
        UnitDefinition(
            f"gram_{name}",  # name
            f"g_{name}",  # symbol
            (),  # aliases
            GenericPAGOSConverter(scale=1 / molar_mass),  # converter
            UnitsContainer({f"mol_{name}": 1}),  # reference unit
        )
    )
    ureg.define(
        UnitDefinition(
            f"cubic_centimeter_STP_{name}",  # name
            f"ccSTP_{name}",  # symbol
            (f"cm3STP_{name}", f"cc_STP_{name}", f"cm3_STP_{name}"),  # aliases
            GenericPAGOSConverter(scale=1 / molar_volume),  # converter
            UnitsContainer({f"mol_{name}": 1}),  # reference unit
        )
    )
    # for the conversion of generic gas units, see PAGOSQuantity.of
    _MOLAR_MASSES_G_G_PER_MOL_G[name] = molar_mass
    _MOLAR_VOLUMES_CCSTP_G_PER_MOL_G[name] = molar_volume
    gas_names.append(name)


class PAGOSQuantity(UnitRegistry.Quantity):
    def __new__(cls, value, units=None, gas: str = None):
        if isinstance(units, PAGOSUnit):
            units = str(units)
        inst = super().__new__(cls, value, units)
        if cls.are_units_generic_gas_units(inst):
            if gas:
                units = cls.change_generic_units_to_specific(inst.units, gas)
                expr = value
            else:
                expr = sympify(value)
            inst = super().__new__(cls, expr, units)
        return inst

    @classmethod
    def are_units_generic_gas_units(cls, inst: PAGOSQuantity):
        unit_items = [u for u in inst.units._units.unit_items()]
        for u in unit_items:
            if u[0].endswith("_gas"):
                return True
        return False

    @classmethod
    def change_generic_units_to_specific(cls, units: pint.Unit, gas: str):
        """Replaces all instances of generic gas suffixes with specific gas"""
        unit_items = [u for u in units._units.unit_items()]
        for i, u in enumerate(unit_items):
            if u[0].endswith("_gas"):
                unit_items[i] = (u[0].replace("_gas", f"_{gas}"), u[1])
        changed_units = units._REGISTRY.Unit(UnitsContainer(unit_items))
        return changed_units

    def to(
        self, other=None, *contexts, gas: str | None = None, block=False, **ctx_kwargs
    ) -> PAGOSQuantity:
        other = to_units_container(other, self._REGISTRY)
        # block argument prevents infinite recursion
        if not block and ((g := gas) or (g := self.units.gas)):
            changed_units = self.change_generic_units_to_specific(self.units, g)
            changed_other = self.change_generic_units_to_specific(
                self._REGISTRY.Unit(other), g
            )
            quant_with_changed_units = self._REGISTRY.Quantity(
                self.magnitude, changed_units
            )
            return quant_with_changed_units.to(
                changed_other, *contexts, block=True, **ctx_kwargs
            )

        return super().to(other, *contexts, **ctx_kwargs)

    def of(self, gas: str) -> PAGOSQuantity:
        """Calculates a specific quantity of gas, given a generic form.
        For example:
        ```python
        >>> x = pQ(4, "g_gas")
        >>> x.of("He")
        4 gram_He
        >>> y = x.to("mol_gas")
        >>> y
        4/mₘ mole_gas
        >>> y.of("He")
        0.999349922875170 mole_He
        ```

        Args:
            gas (str): Gas for which to evaluate the quantity.

        Returns:
            PAGOSQuantity: Result of substitution.
        """
        specific_mmol = _MOLAR_MASSES_G_G_PER_MOL_G[gas]
        specific_vmol = _MOLAR_VOLUMES_CCSTP_G_PER_MOL_G[gas]

        submag = self.magnitude.subs(((v_mol, specific_vmol), (m_mol, specific_mmol)))
        specific_units = self.change_generic_units_to_specific(self.units, gas)
        return self._REGISTRY.Quantity(submag, specific_units)


class PAGOSUnit(pint.UnitRegistry.Unit):
    """Same as regular Pint unit, but includes a gas property."""

    def __init__(self, units):
        super().__init__(units)
        self.gas = None
        # find any specific gas in the unit and set the corresponding attribute, e.g.
        # "Ar" for mole_Ar / kilogram
        for unit_name, _ in self._units.unit_items():
            suffix = unit_name.rpartition("_")[2]
            if suffix in gas_names:
                if self.gas:
                    self.gas = "multiple"
                    break
                self.gas = suffix

    @property
    def gas(self):
        return self.__gas

    @gas.setter
    def gas(self, new_gas):
        self.__gas = new_gas


# Pint checks unit scales with math.isnan, which fails on the SymPy symbols of generic
# gas units (vₘ, mₘ): a symbol is never NaN.
def _isnan_or_symbolic(x):
    return not isinstance(x, Expr) and isnan(x)


_pint_registry.isnan = _isnan_or_symbolic


class PAGOSContextRegistry(pint.registry.GenericUnitRegistry[PAGOSQuantity, PAGOSUnit]):
    """
    Default `UnitRegistry` from which all quantities dealt with by PAGOS should be derived.
    """

    Quantity: TypeAlias = PAGOSQuantity
    Unit: TypeAlias = PAGOSUnit



ureg = PAGOSContextRegistry(default_as_delta=False)
initialise_PAGOS_units(ureg)
for gas_info in gases_info.values():
    define_gas_units(
        ureg,
        gas_info["name"],
        gas_info["mmol [g_g/mol_g]"],
        gas_info["vmol [ccSTP_g/mol_g]"],
    )


def pQ(value, units, gas: str = None) -> PAGOSQuantity:
    return ureg.Quantity(value, units, gas=gas)


if __name__ == "__main__":
    print(pQ(1, "mol_g").to("g_g"))
    print(pQ(1, "mol_g").to("g_g").of("He"))
    print(pQ(1, "mol_g").to("mg_g", gas="Ar"))
    print(pQ(1, "mol_g").of("He").to("g_g"))

    x = pQ(1, "mol_g/m")
    print(x.to("g_g/cm").of("He"))
    print(x.to("ccSTP_g/mm").of("He"))
    print(x.to("g_g/m").to("ccSTP_g/m").of("Ar"))

    print(x.to("g_g/m"))
    print(pQ(4, "g_g").to("mol_g").of("He"))
