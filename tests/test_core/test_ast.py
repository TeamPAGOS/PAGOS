"""Unit tests for the AST manipulation performed in unit_aware."""

import inspect
from ast import parse

import numpy as np
from pagos.exceptions import PAGOSUnitError
import pint
import pytest
from pytest import approx, raises

import pagos.core as core
from pagos.core import fixmc, mc, unit_aware, unit_lookup
from pagos.core import unit_aware as aliased_unit_aware
from pagos.units import PAGOSQuantity, pQ

# global constants, used to test that they are inlined into rewritten functions
HEIGHT = pQ(2, "m")
SPEEDS = {"walking": pQ(3.6, "km/hr")}
MASSES = {"He": pQ(2, "g_He"), "Ar": pQ(3, "g_Ar")}
# plain-number globals, inlined as dimensionless constants
FACTOR = 2.0
TIME_INDEX = 1


def test_AST_with_to_inside_function():
    @unit_aware({"a": "kg", "b": "g"}, "kg")
    def myfunc1(a, b):
        b = b.to("kg")
        a = a.to("g")
        c = 2 * a - b
        return a + b + c

    assert myfunc1.fast(1, 2) == 3


def test_units_for_something_that_is_not_a_parameter_raises():
    # e.g. a model copied from another, with A renamed to zeta in the signature only
    with raises(ValueError, match=r"units for A, which is not a parameter") as e:

        @unit_aware({"T": "degC", "A": "mol/kg"}, "mol/kg")
        def myfunc_unknown_key(T, omega, zeta):
            return zeta

    assert "Parameters without units: omega, zeta." in str(e.value)

    with raises(ValueError, match=r"units for b, c, which are not parameters"):

        @unit_aware({"a": "m", "b": "m", "c": "m"}, "m")
        def myfunc_unknown_keys(a):
            return a


def test_AST_with_simple_multiplication():
    @unit_aware({"a": "m", "b": "s^-1"}, "km/hr")
    def myfunc2(a, b):
        return a * b

    assert myfunc2.fast(1, 2) == 7.2


def test_AST_with_simple_comparison():
    @unit_aware({"a": "m", "b": "mm", "c": "cm"}, None)
    def myfunc3(a, b, c):
        return a < b <= c

    assert myfunc3.fast(1, 2, 3) == False


def test_AST_with_conditional():
    @unit_aware({"a": "N", "b": "g*cm", "c": "hr^2"}, "kN^2")
    def myfunc4(a, b, c):
        d = a - b / c
        e = d**2
        if a < d:
            return e
        else:
            return a**2

    assert myfunc4.fast(1, 2, 3) == 1e-6


# Defined at module level: rewritten functions can only see module globals, not
# variables local to an enclosing function (e.g. a test function)
@unit_aware({"a": "m", "b": "s^-1"}, "km/hr")
def inner_speed(a, b):
    return a * b


def test_AST_with_nested_unit_aware_functions():
    @unit_aware({"a": "km", "b": "s^-1", "d": "m/s"}, "km/hr")
    def my_compound_func(a, b, d):

        c = inner_speed(a, b)
        e = d + c
        return e + d

    assert my_compound_func.fast(0.001, 2, 3) == 28.8


def test_AST_with_nested_unpacking():
    @unit_aware({"a": "kg", "b": "g", "c": "mg"}, "g")
    def myfunc5(a, b, c):
        x, (y, z) = a, (b, c)
        return x + y + z

    # 1 kg + 2 g + 3 mg = 1002.003 g
    assert myfunc5.fast(1, 2, 3) == approx(1002.003)


def test_AST_with_multiple_targets():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc6(a, b):
        x = y = a
        return x + y + b

    # 1 kg + 1 kg + 2 g = 2002 g
    assert myfunc6.fast(1, 2) == approx(2002)


def test_AST_with_global_constant():
    @unit_aware({"a": "cm"}, "cm")
    def myfunc7(a):
        return a + HEIGHT

    # 1 cm + 2 m = 201 cm
    assert myfunc7.fast(1) == approx(201)


def test_AST_with_global_constant_key_lookup():
    @unit_aware({"t": "s"}, "m")
    def myfunc8(t):
        return SPEEDS["walking"] * t

    # 3.6 km/hr = 1 m/s, for 2 s = 2 m
    assert myfunc8.fast(2) == approx(2)


def test_lookup_with_generic_gas_units():
    @unit_lookup("mg_g")
    def mass_of(gas):
        return MASSES[gas]

    # generic mg_g becomes mg_He / mg_Ar, depending on the gas argument
    assert mass_of.fast("He") == approx(2000)
    assert mass_of.fast("Ar") == approx(3000)


# Defined at module level: rewritten functions can only see module globals, not
# variables local to an enclosing function (e.g. a test function)
@unit_lookup(["m", "s"])
def get_distance_and_time():
    return [pQ(1, "km"), pQ(1, "min")]


def test_lookup_inside_unit_aware_function():
    @unit_aware({}, "m/s")
    def myfunc9():
        d, t = get_distance_and_time()
        return d / t

    # 1 km / 1 min = 1000 m / 60 s
    assert myfunc9.fast() == approx(1000 / 60)


def test_AST_with_subscripted_argument():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc12(a, b):
        return a[0] + b

    # every element of a is in kg: 1 kg + 2 g = 1002 g
    assert myfunc12.fast(np.array([1.0, 2.0]), 2) == approx(1002)


def test_AST_with_constant_index_into_list_of_units():
    @unit_aware({}, "m/s")
    def myfunc13():
        c = get_distance_and_time()
        return c[0] / c[1]

    # c[0] is in m, c[1] in s: 1 km / 1 min = 1000 m / 60 s
    assert myfunc13.fast() == approx(1000 / 60)


def test_AST_with_negative_index_into_list_of_units():
    @unit_aware({}, "m/s")
    def myfunc15():
        c = get_distance_and_time()
        return c[-2] / c[-1]

    # c[-2] is in m, c[-1] in s: 1 km / 1 min = 1000 m / 60 s
    assert myfunc15.fast() == approx(1000 / 60)


def test_AST_with_variable_index_into_list_of_units_raises():
    with raises(NotImplementedError):

        @unit_aware({"i": None}, "m")
        def myfunc14(i):
            c = get_distance_and_time()
            return c[i]


def test_AST_with_unknown_method_on_value_with_units_raises():
    with raises(NotImplementedError):

        @unit_aware({"a": "kg", "b": "g"}, "g")
        def myfunc16(a, b):
            return a.m_as("g") + b


def test_AST_with_numpy_ufunc_with_one_argument():
    @unit_aware({"a": "m^2", "b": "cm"}, "cm")
    def myfunc17(a, b):
        return np.sqrt(a) + b

    # sqrt(4 m^2) + 3 cm = 2 m + 3 cm = 203 cm
    assert myfunc17.fast(4, 3) == approx(203)


def test_AST_with_python_abs():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def absolute_difference(a, b):
        return abs(a - b)

    # |1 kg - 3000 g| = |1 kg - 3 kg| = 2 kg = 2000 g
    assert absolute_difference.fast(1, 3000) == approx(2000)


def test_AST_with_numpy_ufunc_with_consistent_inputs():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc18(a, b):
        return np.maximum(a, b)

    # max(1 kg, 2000 g): b is converted to kg first, then the result to g
    assert myfunc18.fast(1, 2000) == approx(2000)


def test_AST_with_numpy_function():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc19(a, b):
        return np.sum(a) + b

    # 1 kg + 2 kg + 2 g = 3002 g
    assert myfunc19.fast(np.array([1.0, 2.0]), 2) == approx(3002)


def test_AST_with_numpy_function_with_offset_units():
    @unit_aware({"T": "degC"}, "K")
    def myfunc20(T):
        return np.mean(T)

    # mean of 10 and 20 degC = 15 degC = 288.15 K
    assert myfunc20.fast(np.array([10.0, 20.0])) == approx(288.15)


def test_AST_with_numpy_function_with_squared_units():
    @unit_aware({"a": "kg"}, "g^2")
    def myfunc21(a):
        return np.var(a)

    # variance of 1 and 3 kg = 1 kg^2 = 1e6 g^2
    assert myfunc21.fast(np.array([1.0, 3.0])) == approx(1e6)


def test_AST_with_numpy_method_is_rewritten_as_function():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc22(a, b):
        return a.sum() + b

    # works on arrays: 1 kg + 2 kg + 2 g = 3002 g
    assert myfunc22.fast(np.array([1.0, 2.0]), 2) == approx(3002)
    # and on plain floats, which have no .sum() method: 1 kg + 2 g = 1002 g
    assert myfunc22.fast(1.0, 2) == approx(1002)


def test_AST_with_unsupported_numpy_function_raises():
    with raises(NotImplementedError):

        @unit_aware({"a": "kg"}, "kg")
        def myfunc23(a):
            # units would be kg^n, with n the length of a
            return np.prod(a)


def test_AST_with_zero_takes_any_units():
    @unit_aware({"a": "kg"}, "g")
    def myfunc24(a):
        return 0 - a + 0

    # 0 - 1 kg + 0 = -1 kg = -1000 g
    assert myfunc24.fast(1) == approx(-1000)


def test_AST_with_zero_in_comparison():
    @unit_aware({"a": "kg"}, None)
    def myfunc25(a):
        return 0 < a

    assert myfunc25.fast(1) == True
    assert myfunc25.fast(-1) == False


def test_AST_with_zero_in_numpy_function():
    @unit_aware({"a": "kg"}, "g")
    def myfunc26(a):
        return np.maximum(0, a)

    # max(0, 1 kg) = 1000 g, max(0, -1 kg) = 0 g
    assert myfunc26.fast(1) == approx(1000)
    assert myfunc26.fast(-1) == approx(0)


@pytest.mark.parametrize(
    "units_in, units_out",
    [("degC", "K"), ("K", "degC"), ("degC", "mK"), ("degC", "degF"), ("K", "degF"), ("degF", "degC")],
)
def test_AST_converts_temperatures_with_their_offset(units_in, units_out):
    @unit_aware({"T": units_in}, units_out)
    def same_temperature(T):
        return T

    # as Pint converts it, e.g. 3 degC = 276.15 K = 276150 mK = 37.4 degF
    expected = pQ(3, units_in).to(units_out).magnitude
    assert same_temperature.fast(3) == approx(expected)


def test_AST_refuses_offset_units_in_compound_units():
    def same_rate(r):
        return r

    # as in Pint, degC/s cannot be converted (offset unit in a compound unit):
    # a rate should be written in delta_degC/s
    with pytest.raises(PAGOSUnitError):
        unit_aware({"r": "degC/s"}, "degF/min")(same_rate)


A_PER_K = pQ(1, "kg/m^3/K")


def a_times_T(T):
    return A_PER_K * T


def two_times_T(T):
    return 2 * T


def T_over_a(T):
    return T / A_PER_K


def T_squared(T):
    return T**2


@pytest.mark.parametrize("func", [a_times_T, two_times_T, T_over_a, T_squared])
def test_AST_refuses_offset_units_in_multiplication_as_pint(func):
    # as in Pint, a temperature with an offset (degC) cannot be multiplied, divided
    # or raised to a power: it must first be made a difference, e.g. T - 0 degC
    with pytest.raises(pint.OffsetUnitCalculusError):
        func(pQ(20, "degC"))
    with pytest.raises(pint.OffsetUnitCalculusError):
        unit_aware({"T": "degC"}, None)(func).fast(20)


def test_AST_allows_offset_units_made_differences():
    @unit_aware({"T": "degC"}, "kg/m^3*K")
    def density_term(T):
        T = T - pQ(0, "degC")
        return pQ(1, "kg/m^3/K") * T**2

    # 20 degC - 0 degC = 20 delta_degC; (20 K)^2 * 1 kg/m^3/K = 400 kg/m^3 * K
    assert density_term.fast(20) == approx(400)


def test_AST_with_zero_and_offset_units():
    @unit_aware({"T": "degC"}, "K")
    def myfunc27(T):
        return T + 0

    # as in Pint, the 0 takes the units of T (0 degC, not 0 K): 10 degC = 283.15 K
    assert myfunc27.fast(10) == approx(283.15)


def test_AST_with_nan_takes_any_units():
    @unit_aware({"a": "kg"}, "g")
    def myfunc32(a):
        return np.nan + a

    # as in Pint, NaN can be added to a value with units
    assert np.isnan(myfunc32.fast(1))


def test_AST_with_nonzero_number_and_units_raises():
    with raises(PAGOSUnitError):

        @unit_aware({"a": "kg"}, "kg")
        def myfunc28(a):
            return a + 5


def test_AST_with_plain_number_global():
    @unit_aware({"a": "kg"}, "g")
    def myfunc29(a):
        return FACTOR * a

    # 2 * 1 kg = 2000 g
    assert myfunc29.fast(1) == approx(2000)


def test_AST_with_numpy_constant():
    @unit_aware({"r": "m"}, "cm")
    def myfunc30(r):
        return 2 * np.pi * r

    # circumference of a circle with r = 1 m, in cm
    assert myfunc30.fast(1) == approx(200 * np.pi)


def test_AST_with_integer_global_as_index():
    @unit_aware({}, "s")
    def myfunc31():
        c = get_distance_and_time()
        return c[TIME_INDEX]

    # c[1] is 1 min = 60 s
    assert myfunc31.fast() == approx(60)


def test_AST_with_argument_without_units_passed_to_unit_aware_function_raises():
    with raises(TypeError):

        # inner_speed expects `a` in m, but `a` is declared without units here
        @unit_aware({"a": None, "b": "s^-1"}, "km/hr")
        def myfunc33(a, b):
            return inner_speed(a, b)


def test_AST_with_class_in_type_annotation():
    @unit_aware({"a": "kg"}, "g")
    def myfunc34(a: float | PAGOSQuantity) -> PAGOSQuantity:
        return a

    # PAGOSQuantity (the class) is not mistaken for a quantity to inline
    assert myfunc34.fast(1) == approx(1000)


def test_AST_with_annotated_assignment():
    @unit_aware({"a": "kg", "b": "g"}, "g")
    def myfunc35(a, b):
        x: float = a + b
        return x

    # the annotation is removed, so x gets units like in a normal assignment
    assert myfunc35.fast(1, 2) == approx(1002)


# Calls to unit-aware functions are recognised by the units stored on the function,
# not by its name. Helpers at module level (see inner_speed).
aliased_speed = inner_speed


def make_length_function(units_out):
    @unit_aware({"a": "m"}, units_out)
    def length(a):
        return a

    return length


# two different functions, both called `length`
length_in_cm = make_length_function("cm")
length_in_m = make_length_function("m")


@unit_aware({"S": "permille", "T": "degC"}, "permille")
def salinity_with_reordered_units(T, S):
    return S


def test_AST_with_aliased_unit_aware_function():
    @unit_aware({"a": "km", "b": "s^-1"}, "m/s")
    def myfunc36(a, b):
        return aliased_speed(a, b)

    # 1 km * 2 /s = 2000 m/s
    assert myfunc36.fast(1, 2) == approx(2000)


def test_AST_with_decorator_written_through_module_or_alias():
    # the decorator must be removed before rewriting, however it is written
    @core.unit_aware({"a": "km"}, "m")
    def myfunc_module(a):
        return a

    @aliased_unit_aware({"a": "km"}, "m")
    def myfunc_alias(a):
        return a

    # 1 km = 1000 m
    assert myfunc_module.fast(1) == approx(1000)
    assert myfunc_alias.fast(1) == approx(1000)


def test_AST_with_unit_aware_functions_with_the_same_name():
    @unit_aware({"a": "m"}, "m")
    def myfunc37(a):
        return length_in_cm(a)

    # 1 m: length_in_cm returns 100 (cm), converted back to 1 m
    assert myfunc37.fast(1) == approx(1)


# a global with the same name as a local variable in the test below
shadowed = 5.0


def test_AST_with_local_variable_with_the_same_name_as_a_global():
    @unit_aware({"a": "m"}, "m")
    def myfunc_shadowing(a):
        # the units of length_in_cm(a) are not known in the first cycle, so the local
        # `shadowed` must be recognised as local by its assignment alone
        shadowed = length_in_cm(a)
        return shadowed + a

    # 1 m + 1 m = 2 m (the global `shadowed`, 5.0, must not be used)
    assert myfunc_shadowing.fast(1) == approx(2)


def test_AST_with_keyword_arguments_to_unit_aware_function():
    @unit_aware({"a": "km", "b": "s^-1"}, "m/s")
    def myfunc38(a, b):
        return inner_speed(b=b, a=a)

    # a is converted from km to m, although it is passed by keyword
    assert myfunc38.fast(1, 2) == approx(2000)


def test_AST_with_decorator_units_in_different_order_than_parameters():
    @unit_aware({"T": "K", "S": "percent"}, "permille")
    def myfunc39(T, S):
        return salinity_with_reordered_units(T, S)

    # S is paired with the parameter S (not with the second entry of the
    # decorator's dict): 3.5 percent = 35 permille
    assert myfunc39.fast(283.15, 3.5) == approx(35)


def test_AST_with_unary_minus():
    @unit_aware({"a": "kJ", "b": "J"}, "")
    def myfunc10(a, b):
        return -a / b

    # -1 kJ / 2 J = -500
    assert myfunc10.fast(1, 2) == approx(-500)


def test_AST_with_quantity_written_inside_function():
    @unit_aware({"a": "m"}, "m")
    def myfunc11(a):
        return a + pQ(5, "cm")

    # 1 m + 5 cm = 1.05 m
    assert myfunc11.fast(1) == approx(1.05)


def test_gas_dependent_function_is_specialised_per_gas():
    @unit_aware({"gas": None, "n": "mol_g"}, "g_g")
    def amount_to_mass(gas, n):
        return n

    # the conversion mol -> g uses the molar mass of the gas in question
    assert amount_to_mass.fast("He", 1) == approx(4.002602, rel=1e-4)
    assert amount_to_mass.fast("Ar", 1) == approx(39.948, rel=1e-4)
    # one rewritten version per gas
    assert set(amount_to_mass.fast.specialised) == {"He", "Ar"}


# units for .to(), defined outside the function
GRAMS = "g_g"
UNITS = {"mass": "g_Ar", "unit": pQ(1, "g_Ar").units}


def test_to_with_units_that_are_not_a_plain_string():
    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def f_string(gas, m):
        return m.to(f"g_{gas}")

    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def keyword(gas, m):
        return m.to(other=f"g_{gas}")

    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def global_string(gas, m):
        return m.to(GRAMS)

    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def global_in_dict(gas, m):
        return m.to(UNITS["mass"])

    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def global_unit(gas, m):
        return m.to(UNITS["unit"])

    for function in (f_string, keyword, global_string, global_in_dict, global_unit):
        result = function("Ar", 2)
        assert result.magnitude == approx(2000)
        assert result.units == pQ(1, "g_Ar").units
        assert function.fast("Ar", 2.0) == approx(2000)
    assert f_string("Ne", 2).units == pQ(1, "g_Ne").units


def test_to_with_units_only_known_when_the_function_runs_raises():
    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def local_variable(gas, m):
        units = "g_Ar"
        return m.to(units)

    @unit_aware({"gas": None, "m": "kg_g"}, None)
    def no_units(gas, m):
        return m.to()

    for function in (local_variable, no_units):
        with raises(NotImplementedError, match="Cannot determine the units in `m.to"):
            function("Ar", 2)


def test_decorating_a_function_twice_keeps_the_units_of_each_decoration():
    def amount_to_mass(gas, n):
        return n

    in_mol = unit_aware({"gas": None, "n": "mol_g"}, "g_g")(amount_to_mass)
    assert in_mol.fast("He", 1) == approx(4.002602, rel=1e-4)

    # decorating the same original again must not change the units of the first
    # decoration, also for gases it rewrites only later (here Ar)
    in_mmol = unit_aware({"gas": None, "n": "mmol_g"}, "g_g")(amount_to_mass)
    assert in_mol.fast("Ar", 1) == approx(39.948, rel=1e-4)
    assert in_mmol.fast("Ar", 1) == approx(0.039948, rel=1e-4)


# Monte Carlo: mc(r)(x) becomes x * _mc_i, with the factor _mc_i passed to the fast
# version only (1 by default)

# a relative error given as a global constant
MC_ERROR = 0.02


def test_mc_multiplies_by_the_factor_passed_to_fast():
    @unit_aware({"a": "km"}, "m")
    def myfunc_mc(a):
        return mc(0.05)(a)

    assert myfunc_mc.fast.mc_sites == {"_mc_0": 0.05}
    # without a factor there is no MC; the km -> m conversion is unaffected
    assert myfunc_mc.fast(1) == approx(1000)
    assert myfunc_mc.fast(1, _mc_0=1.1) == approx(1100)
    assert myfunc_mc.fast(1, _mc_0=np.array([0.9, 1.1])) == approx([900, 1100])


def test_normal_mode_has_no_mc():
    @unit_aware({"a": "m"}, "m")
    def myfunc_mc_normal(a):
        return mc(0.05)(a)

    assert myfunc_mc_normal(2) == pQ(2, "m")
    with raises(TypeError):
        myfunc_mc_normal(2, _mc_0=1.1)


def test_mc_sites_are_named_in_source_order():
    @unit_aware({"a": "m", "b": "m"}, "m")
    def myfunc_mc_sites(a, b):
        c = fixmc(0.01)(a)
        return c + mc(MC_ERROR)(b)

    assert myfunc_mc_sites.fast.mc_sites == {"_mc_0": 0.01, "_mc_1": 0.02}
    # 1 * 2 + 2 * 3
    assert myfunc_mc_sites.fast(1, 2, _mc_0=2, _mc_1=3) == approx(8)


def test_mc_in_gas_dependent_function():
    @unit_aware({"gas": None, "n": "mol_g"}, "g_g")
    def amount_to_mass_mc(gas, n):
        return mc(0.05)(n)

    # every gas version takes the same factor
    assert amount_to_mass_mc.fast("He", 1, _mc_0=2) == approx(2 * 4.002602, rel=1e-4)
    assert amount_to_mass_mc.fast(gas="Ar", n=1, _mc_0=2) == approx(2 * 39.948, rel=1e-4)


def test_mc_with_relative_error_not_known_at_decoration_raises():
    with raises(ValueError, match="relative error"):

        @unit_aware({"a": "m", "error": None}, "m")
        def myfunc_mc_argument_error(a, error):
            return mc(error)(a)


# what one mc() factor is shared by in an MC fit: all ways of writing it
SAMPLES, TRACERS, BOTH = ("samples",), ("tracers",), ("samples", "tracers")


@pytest.mark.parametrize(
    "written, axes",
    [
        (("samples",), SAMPLES),
        (("s",), SAMPLES),
        ("s", SAMPLES),
        ("samples", SAMPLES),  # also ("samples") without its comma
        (("tracers",), TRACERS),
        (("t",), TRACERS),
        ("t", TRACERS),
        ("tracers", TRACERS),
        (("samples", "tracers"), BOTH),
        (("s", "t"), BOTH),
        (("t", "s"), BOTH),
        ("st", BOTH),
        ("ts", BOTH),
        ("both", BOTH),
        ((), ()),
        (None, ()),
    ],
)
def test_parse_share(written, axes):
    assert core.parse_share(written) == axes


@pytest.mark.parametrize("written", ["x", ("samples", "gases"), "sx", 1, True])
def test_parse_share_of_something_else_raises(written):
    with raises(ValueError, match="share="):
        core.parse_share(written)


MC_SHARE = "t"


def test_mc_share_is_known_at_decoration():
    @unit_aware({"a": "m", "b": "m"}, "m")
    def myfunc_mc_share(a, b):
        return mc(0.01)(a) + mc(0.01, share="st")(b) + fixmc(0.01, share=MC_SHARE)(a)

    # the default is ("samples",)
    assert myfunc_mc_share.fast.mc_share == {
        "_mc_0": SAMPLES,
        "_mc_1": BOTH,
        "_mc_2": TRACERS,
    }
    # share does not change what the factors do
    assert myfunc_mc_share.fast(1, 2, _mc_0=2, _mc_1=3, _mc_2=4) == approx(12)


def test_mc_share_written_wrongly_raises_at_decoration():
    with raises(ValueError, match="share="):

        @unit_aware({"a": "m"}, "m")
        def myfunc_mc_bad_share(a):
            return mc(0.01, share="gases")(a)

    with raises(ValueError, match="share"):

        @unit_aware({"a": "m", "share": None}, "m")
        def myfunc_mc_argument_share(a, share):
            return mc(0.01, share=share)(a)

    with raises(ValueError, match="share=..."):

        @unit_aware({"a": "m"}, "m")
        def myfunc_mc_other_keyword(a):
            return mc(0.01, shared="t")(a)


# Monte Carlo through called functions: h is called by g, g three times by f
# (the third time inside fixmc, which blocks all MC within it)

C_MC, D_MC = 2.0, 3.0


@unit_aware({"T": "K"}, "K")
def h_mc(T):
    return C_MC * mc(0.02)(T)


@unit_aware({"gas": None, "T": "K"}, "K")
def g_mc(gas, T):
    return mc(0.05)(D_MC) * h_mc(T)


@unit_aware({"gas": None, "T": "K", "A": "dimensionless"}, "K")
def f_mc(gas, T, A):
    return g_mc(gas, T) + A * g_mc(gas, 2 * T) + fixmc(0.01)(g_mc(gas, 3 * T) + mc(0.5)(T))


def test_mc_sites_of_called_functions_are_passed_up():
    assert h_mc.fast.mc_sites == {"_mc_0": 0.02}
    # g's own, then h's
    assert g_mc.fast.mc_sites == {"_mc_0": 0.05, "_mc_1": 0.02}
    # g's two sites for each of the first two calls, then the fixmc; nothing from
    # inside the fixmc (neither the third call nor mc(0.5))
    assert f_mc.fast.mc_sites == {"_mc_0": 0.05, "_mc_1": 0.02, "_mc_2": 0.05, "_mc_3": 0.02, "_mc_4": 0.01}


def test_each_factor_reaches_its_own_call():
    # g(x) = D * h(x), h(x) = C * x; with T = 1, A = 1:
    # f = g(1) + g(2) + (g(3) + 1) = 6 + 12 + 19 = 37
    assert f_mc.fast("He", 1.0, 1.0) == approx(37)
    # doubling g's or h's factor in the first call doubles that call only, ...
    assert f_mc.fast("He", 1.0, 1.0, _mc_0=2.0) == approx(37 + 6)
    assert f_mc.fast("He", 1.0, 1.0, _mc_1=2.0) == approx(37 + 6)
    # ... and in the second call the second call only
    assert f_mc.fast("He", 1.0, 1.0, _mc_2=2.0) == approx(37 + 12)
    assert f_mc.fast("He", 1.0, 1.0, _mc_3=2.0) == approx(37 + 12)
    # the fixmc factor scales its whole expression
    assert f_mc.fast("He", 1.0, 1.0, _mc_4=2.0) == approx(37 + 19)


def test_mc_descriptions_say_where_each_site_comes_from():
    descriptions = f_mc.fast.mc_descriptions
    assert list(descriptions) == list(f_mc.fast.mc_sites)

    # line of the body (decorator, def, return) of each function
    def body_line(f):
        return inspect.getsourcelines(f)[1] + 2

    h, g, f = body_line(h_mc), body_line(g_mc), body_line(f_mc)
    # the value inside mc(r)(...) is abbreviated to 3 letters
    assert descriptions["_mc_0"] == f"mc(0.05)(D_M...) on line {g} ← g_mc(...) on line {f}"
    assert descriptions["_mc_1"] == (
        f"mc(0.02)(T) on line {h} ← h_mc(...) on line {g} ← g_mc(...) on line {f}"
    )
    assert descriptions["_mc_4"] == f"fixmc(0.01)(g_m...) on line {f}"


# Structural correlations: one factor used several times in one evaluation


@unit_aware({"T": "K"}, "K")
def part_mc(T):
    return mc(0.02)(T)


@unit_aware({"T": "K"}, "K")
def with_loop_mc(T):
    total = 0 * T
    for _ in range(3):
        total = total + part_mc(T) + mc(0.01)(T)
    return total + part_mc(T)


@unit_aware({"T": "K"}, "K")
def with_comprehension_mc(T):
    return sum([part_mc(T) for _ in range(3)]) + mc(0.03)(T)


@unit_aware({"T": "K"}, "K")
def calls_shared_mc(T):
    return with_loop_mc(T) + fixmc(0.1)(with_comprehension_mc(T))


def test_mc_in_a_loop_is_marked_as_shared():
    # part_mc(T) and mc(0.01) in the loop are shared, part_mc(T) after it is not
    assert list(with_loop_mc.fast.mc_shared) == ["_mc_0", "_mc_1"]
    assert with_loop_mc.fast.mc_shared["_mc_0"].startswith("one factor for all passes of the loop on line ")
    # one factor for all three passes
    assert with_loop_mc.fast(1.0) == approx(7)
    assert with_loop_mc.fast(1.0, _mc_0=2.0) == approx(10)


def test_mc_in_a_comprehension_is_marked_as_shared():
    # mc(0.03) is outside the comprehension
    assert list(with_comprehension_mc.fast.mc_shared) == ["_mc_0"]
    assert "the comprehension on line " in with_comprehension_mc.fast.mc_shared["_mc_0"]


def test_shared_marks_are_passed_up():
    # from with_loop_mc; with_comprehension_mc is inside fixmc, so not a source
    assert calls_shared_mc.fast.mc_shared == {
        "_mc_0": with_loop_mc.fast.mc_shared["_mc_0"],
        "_mc_1": with_loop_mc.fast.mc_shared["_mc_1"],
    }


def test_mc_called_function_defined_after_the_caller_raises(tmp_path, monkeypatch):
    (tmp_path / "late_definition.py").write_text(
        "from pagos.core import unit_aware, mc\n"
        "\n"
        "@unit_aware({'T': 'K'}, 'K')\n"
        "def caller(T):\n"
        "    return later(T)\n"
        "\n"
        "@unit_aware({'T': 'K'}, 'K')\n"
        "def later(T):\n"
        "    return mc(0.02)(T)\n"
    )
    monkeypatch.syspath_prepend(tmp_path)
    with raises(NameError, match="calls `later`, which is not defined yet"):
        __import__("late_definition")


# Normal mode: quantities out, quantities (or bare numbers in default units) in


@unit_aware({"a": "m", "b": "s^-1"}, "km/hr")
def normal_mode_speed(a, b):
    return a * b


def test_normal_mode_returns_quantity():
    result = normal_mode_speed(1, 2)
    assert result.units == pQ(1, "km/hr").units
    assert result.magnitude == approx(7.2)


def test_normal_mode_converts_quantity_arguments():
    # 100 cm = 1 m; 120 /min = 2 /s; bare numbers are taken in the default units
    assert normal_mode_speed(pQ(100, "cm"), pQ(120, "1/min")).magnitude == approx(7.2)
    assert normal_mode_speed(pQ(100, "cm"), 2).magnitude == approx(7.2)


def test_normal_mode_lookup_returns_quantities():
    d, t = get_distance_and_time()
    assert d.units == pQ(1, "m").units and d.magnitude == approx(1000)
    assert t.units == pQ(1, "s").units and t.magnitude == approx(60)


def test_normal_mode_gas_units_are_specific():
    @unit_aware({"gas": None, "n": "mol_g"}, "g_g")
    def normal_mode_amount_to_mass(gas, n):
        return n

    # 2 mol of He = 8.005 g of He
    result = normal_mode_amount_to_mass("He", pQ(2, "mol_He"))
    assert result.units == pQ(1, "g_He").units
    assert result.magnitude == approx(2 * 4.002602, rel=1e-4)


def test_normal_mode_without_units_out_keeps_the_units_of_the_result():
    # the example g in docs/User Guide/Modelling.md: A is given dimensionless units,
    # and units_out=None leaves the result as it is, so it is still dimensionless
    @unit_aware({"gas": None, "A": "dimensionless"}, None)
    def g(gas, A):
        return A

    for A in (0.2, pQ(0.2, "dimensionless"), pQ(20, "percent")):
        result = g("Ar", A)
        assert result.units == pQ(1, "dimensionless").units
        assert result.magnitude == approx(0.2)
    # the fast version still returns bare numbers
    assert g.fast("Ar", 0.2) == approx(0.2)


def test_returned_value_without_units_is_converted_when_called():
    # the example h in docs/User Guide/Modelling.md: PAGOS ignores the units of A
    # (None), so it is let through as it is, and converted to units_out when h is called
    @unit_aware({"gas": None, "A": None}, "dimensionless")
    def h(gas, A):
        return A

    for A in (pQ(0.2, "dimensionless"), pQ(20, "percent")):
        result = h("Ar", A)
        assert result.units == pQ(1, "dimensionless").units
        assert result.magnitude == approx(0.2)
    # a plain number has no units to convert from, and other dimensions cannot be
    # converted to dimensionless
    with raises(PAGOSUnitError, match="plain number"):
        h("Ar", 0.2)
    with raises(PAGOSUnitError, match="meter"):
        h("Ar", pQ(1, "m"))


def test_arithmetic_with_ignored_units():
    # PAGOS ignores the units of x and y (None), so the calculation is left to Pint, or
    # to Python for plain numbers, when the function is called
    @unit_aware({"x": None, "y": None}, None)
    def add(x, y):
        return x + y

    @unit_aware({"x": None, "y": None}, None)
    def subtract(x, y):
        return x - y

    @unit_aware({"x": None, "y": None}, None)
    def multiply(x, y):
        return x * y

    @unit_aware({"x": None, "y": None}, None)
    def divide(x, y):
        return x / y

    assert (add(4, 2), subtract(4, 2), multiply(4, 2), divide(4, 2)) == (6, 2, 8, 2)
    a, b, t = pQ(4.0, "m"), pQ(200.0, "cm"), pQ(2.0, "s")
    for result, expected in (
        (add(a, b), pQ(6, "m")),
        (subtract(a, b), pQ(2, "m")),
        (multiply(a, t), pQ(8, "m*s")),
        (divide(a, t), pQ(2, "m/s")),
    ):
        assert result.units == expected.units
        assert result.magnitude == approx(expected.magnitude)
    with raises(pint.DimensionalityError):
        add(a, t)


def test_arithmetic_with_ignored_units_and_plain_numbers():
    @unit_aware({"x": None, "n": "dimensionless"}, None)
    def f(x, n):
        return FACTOR * x**2 / n

    assert f(3, 2) == approx(9)
    result = f(pQ(3.0, "m"), 2)
    assert result.units == pQ(1, "m^2").units
    assert result.magnitude == approx(9)


def test_result_with_ignored_units_is_converted_when_called():
    @unit_aware({"x": None, "y": None}, "km/hr")
    def speed(x, y):
        return x / y

    result = speed(pQ(10.0, "m"), pQ(1.0, "s"))
    assert result.units == pQ(1, "km/hr").units
    assert result.magnitude == approx(36)


@pytest.mark.parametrize("x_units, y_units", [(None, "s"), ("s", None)])
def test_arithmetic_with_ignored_and_known_units_raises(x_units, y_units):
    # the argument in s is a plain number inside the rewritten function, so its units
    # would be lost without any error
    match = r"ignores \(None\).*'second'"
    units = {"x": x_units, "y": y_units}
    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def add(x, y):
            return x + y

    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def multiply(x, y):
            return x * y

    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def divide(x, y):
            return x / y


def test_ignored_units_and_percent_raises():
    # percent is dimensionless, but not a plain number: 20 percent is 0.2
    with raises(PAGOSUnitError, match="'percent'"):

        @unit_aware({"x": None, "y": "percent"}, None)
        def f(x, y):
            return x * y


IGNORED = {"x": None, "y": None}


def test_numpy_functions_with_ignored_units():
    # the units of the result are left to Pint, or to NumPy for plain numbers
    @unit_aware(IGNORED, None)
    def f_sqrt(x, y):
        return np.sqrt(x * y)

    @unit_aware(IGNORED, None)
    def f_square(x, y):
        return np.square(x)

    @unit_aware(IGNORED, None)
    def f_cbrt(x, y):
        return np.cbrt(x)

    @unit_aware(IGNORED, None)
    def f_reciprocal(x, y):
        return np.reciprocal(x)

    @unit_aware(IGNORED, None)
    def f_multiply(x, y):
        return np.multiply(x, y)

    @unit_aware(IGNORED, None)
    def f_divide(x, y):
        return np.divide(x, y)

    @unit_aware(IGNORED, None)
    def f_maximum(x, y):
        return np.maximum(x, y)

    @unit_aware(IGNORED, None)
    def f_sum(x, y):
        return np.sum(x)

    @unit_aware(IGNORED, None)
    def f_std(x, y):
        return np.std(x)

    @unit_aware(IGNORED, None)
    def f_var(x, y):
        return np.var(x)

    x, y = np.array([4.0, 9.0]), np.array([9.0, 1.0])
    for f, plain, units in (
        (f_sqrt, np.sqrt(x * y), "m"),
        (f_square, x**2, "m^2"),
        # (Pint rounds the exponent 1/3 to 0.333333)
        (f_cbrt, np.cbrt(x), np.cbrt(pQ(1, "m")).units),
        (f_reciprocal, 1 / x, "m^-1"),
        (f_multiply, x * y, "m^2"),
        (f_divide, x / y, ""),
        (f_maximum, np.maximum(x, y), "m"),
        (f_sum, 13, "m"),
        (f_std, 2.5, "m"),
        (f_var, 6.25, "m^2"),
    ):
        assert f(x, y) == approx(plain)
        result = f(pQ(x, "m"), pQ(y, "m"))
        assert (result / pQ(1, units)).to("dimensionless").magnitude == approx(plain)


def test_numpy_functions_with_ignored_and_known_units_raise():
    # as for +, * and /: the units of y would be lost without any error
    units = {"x": None, "y": "s"}
    match = r"ignores \(None\).*'second'"
    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def f_multiply(x, y):
            return np.multiply(y, x)

    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def f_maximum(x, y):
            return np.maximum(x, y)

    with raises(PAGOSUnitError, match=match):

        @unit_aware(units, None)
        def f_arctan2(x, y):
            return np.arctan2(x, y)

    with raises(PAGOSUnitError, match=match):
        # a literal 0 fits any units, so the result has the ignored units of x

        @unit_aware(units, None)
        def f_maximum_0(x, y):
            return np.maximum(0, x) * y


if __name__ == "__main__":
    test_AST_with_to_inside_function()
    test_AST_with_simple_multiplication()
    test_AST_with_simple_comparison()
    test_AST_with_conditional()
    test_AST_with_nested_unit_aware_functions()
    test_AST_with_nested_unpacking()
    test_AST_with_multiple_targets()
    test_AST_with_global_constant()
    test_AST_with_global_constant_key_lookup()
    test_lookup_with_generic_gas_units()
    test_lookup_inside_unit_aware_function()
    test_AST_with_subscripted_argument()
    test_AST_with_constant_index_into_list_of_units()
    test_AST_with_negative_index_into_list_of_units()
    test_AST_with_variable_index_into_list_of_units_raises()
    test_AST_with_unknown_method_on_value_with_units_raises()
    test_AST_with_numpy_ufunc_with_one_argument()
    test_AST_with_numpy_ufunc_with_consistent_inputs()
    test_AST_with_numpy_function()
    test_AST_with_numpy_function_with_offset_units()
    test_AST_with_numpy_function_with_squared_units()
    test_AST_with_numpy_method_is_rewritten_as_function()
    test_AST_with_unsupported_numpy_function_raises()
    test_AST_with_zero_takes_any_units()
    test_AST_with_zero_in_comparison()
    test_AST_with_zero_in_numpy_function()
    test_AST_with_zero_and_offset_units()
    test_AST_with_nan_takes_any_units()
    test_AST_with_nonzero_number_and_units_raises()
    test_AST_with_plain_number_global()
    test_AST_with_numpy_constant()
    test_AST_with_integer_global_as_index()
    test_AST_with_argument_without_units_passed_to_unit_aware_function_raises()
    test_AST_with_class_in_type_annotation()
    test_AST_with_annotated_assignment()
    test_AST_with_aliased_unit_aware_function()
    test_AST_with_decorator_written_through_module_or_alias()
    test_AST_with_unit_aware_functions_with_the_same_name()
    test_AST_with_local_variable_with_the_same_name_as_a_global()
    test_AST_with_keyword_arguments_to_unit_aware_function()
    test_AST_with_decorator_units_in_different_order_than_parameters()
    test_AST_with_unary_minus()
    test_AST_with_quantity_written_inside_function()
    test_gas_dependent_function_is_specialised_per_gas()
    test_decorating_a_function_twice_keeps_the_units_of_each_decoration()
    test_mc_multiplies_by_the_factor_passed_to_fast()
    test_normal_mode_has_no_mc()
    test_mc_sites_are_named_in_source_order()
    test_mc_in_gas_dependent_function()
    test_mc_with_relative_error_not_known_at_decoration_raises()
    test_normal_mode_returns_quantity()
    test_normal_mode_converts_quantity_arguments()
    test_normal_mode_lookup_returns_quantities()
    test_normal_mode_gas_units_are_specific()
    test_normal_mode_without_units_out_keeps_the_units_of_the_result()
    test_returned_value_without_units_is_converted_when_called()
