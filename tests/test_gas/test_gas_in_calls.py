"""Calls of gas functions for one gas inside a function that runs for another gas."""

import pytest
from pytest import approx

from pagos import pQ
from pagos.core import unit_aware
from pagos.exceptions import PAGOSUnitError
from pagos.gas import calc_Ceq, calc_Cstar, calc_Sc, molmass

T_S = {"T": "degC", "S": "permille"}
GAS_T_S = {"gas": None, **T_S}
REFERENCE = "Ar"

AR = calc_Cstar("Ar", 10, 35).magnitude
NE = calc_Cstar("Ne", 10, 35).magnitude


def check(function, args, magnitude, units):
    # in normal and fast mode
    result = function(*args)
    assert result.magnitude == approx(magnitude, rel=1e-12)
    assert result.units == pQ(1, units).units
    assert function.fast(*args) == approx(magnitude, rel=1e-12)


def test_fixed_gas_in_function_without_gas():
    @unit_aware(T_S, "mol_Ar/kg")
    def argon_solubility(T, S):
        return calc_Cstar("Ar", T, S)

    check(argon_solubility, (10.0, 35.0), AR, "mol_Ar/kg")


def test_ratio_to_a_fixed_gas():
    @unit_aware(GAS_T_S, "mol_g/mol_Ar")
    def positional(gas, T, S):
        return calc_Cstar(gas, T, S) / calc_Cstar("Ar", T, S)

    @unit_aware(GAS_T_S, "mol_g/mol_Ar")
    def keyword(gas, T, S):
        return calc_Cstar(T=T, S=S, gas=gas) / calc_Cstar(T=T, S=S, gas="Ar")

    @unit_aware(GAS_T_S, "mol_g/mol_Ar")
    def global_constant(gas, T, S):
        return calc_Cstar(gas, T, S) / calc_Cstar(REFERENCE, T, S)

    for ratio in (positional, keyword, global_constant):
        check(ratio, ("Ne", 10.0, 35.0), NE / AR, "mol_Ne/mol_Ar")


def test_ratio_of_two_gases_is_not_dimensionless():
    @unit_aware(GAS_T_S, "dimensionless")
    def ratio(gas, T, S):
        return calc_Cstar(gas, T, S) / calc_Cstar("Ar", T, S)

    with pytest.raises(PAGOSUnitError, match="'mole_Ne / mole_Ar'"):
        ratio("Ne", 10, 35)


def test_scaling_the_solubility_of_another_gas():
    @unit_aware(GAS_T_S, "mol_g/kg")
    def scaled(gas, T, S):
        number = calc_Cstar("Ar", T, S) / pQ(1, "mol_Ar/kg")
        return 0.9 * number * pQ(1, f"mol_{gas}/kg")

    check(scaled, ("Ne", 10.0, 35.0), 0.9 * AR, "mol_Ne/kg")


def test_returning_another_gas_raises():
    # it used to be returned as mol_Ne/kg
    @unit_aware(GAS_T_S, "mol_g/kg")
    def argon(gas, T, S):
        return calc_Cstar("Ar", T, S)

    with pytest.raises(PAGOSUnitError, match="'mole_Ar / kilogram'"):
        argon("Ne", 10, 35)
    check(argon, ("Ar", 10.0, 35.0), AR, "mol_Ar/kg")


def test_lookup_of_a_fixed_gas():
    # it used to give 79.08 for Ne, without an error
    @unit_aware({"gas": None}, "g_Ar/mol_Ar")
    def argon_mass(gas):
        return molmass("Ar")

    check(argon_mass, ("Ne",), 39.948, "g_Ar/mol_Ar")


def test_argument_with_units_of_the_fixed_gas():
    @unit_aware(T_S, "mol_CO2/kg")
    def preindustrial(T, S):
        ab = pQ(280e-6, "mol_CO2/mol")
        return calc_Ceq("CO2", T, S, pQ(1, "atm"), ab=ab)

    expected = calc_Ceq("CO2", 10, 35, 1, ab=280e-6).magnitude
    check(preindustrial, (10.0, 35.0), expected, "mol_CO2/kg")


def test_loop_over_gases():
    # The gas is only known when the function runs: fine for a dimensionless result, an
    # error for one with the units of the gas
    @unit_aware(T_S, "dimensionless")
    def sum_of_Sc(T, S):
        total = 0
        for g in ("Ne", "Ar"):
            total = total + calc_Sc(g, T, S)
        return total

    expected = calc_Sc("Ne", 10, 35) + calc_Sc("Ar", 10, 35)
    check(sum_of_Sc, (10.0, 35.0), expected.magnitude, "dimensionless")

    @unit_aware(GAS_T_S, "mol_g/kg")
    def sum_of_Cstar(gas, T, S):
        total = calc_Cstar(gas, T, S)
        for g in ("Ne", "Ar"):
            total = total + calc_Cstar(g, T, S)
        return total

    with pytest.raises(PAGOSUnitError, match="'mole_gas / kilogram'"):
        sum_of_Cstar("Ne", 10, 35)
