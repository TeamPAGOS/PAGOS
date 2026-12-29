"""Adding gases whose solubility or Schmidt number is calculated with the user's own
functions. The gases stay in PAGOS for the rest of the test run."""

import warnings

import numpy as np
import pytest
from pytest import approx

from pagos import GASES, CalcMethod, SolubilityForm, add_gas, builtin_models, gas, pQ
from pagos.constants import K100, MGC
from pagos.core import mc, unit_aware
from pagos.water import calc_kinvisc

UNITS = {"gas": None, "T": "degC", "S": "permille"}
EYRING_O2 = CalcMethod("eyring", {"A": 0.04286, "Ea": 18.70}, "Ferrell 1967")


@unit_aware(UNITS, "mol_g/kg")
def garcia_gordon(gas, T, S):
    """Garcia & Gordon 1992, fit to Benson & Krause"""
    t = T - pQ(0, "degC")
    Ts = np.log((pQ(298.15, "delta_degC") - t) / T.to("K"))
    s = S / pQ(1, "permille")
    lnC = (
        5.80871
        + 3.20291 * Ts
        + 4.17887 * Ts**2
        + 5.10006 * Ts**3
        - 9.86643e-2 * Ts**4
        + 3.80369 * Ts**5
        + s * (-7.01577e-3 - 7.70028e-3 * Ts - 1.13864e-2 * Ts**2 - 9.51519e-3 * Ts**3)
        - 2.75915e-7 * s**2
    )
    return np.exp(lnC) * pQ(1e-6, "mol_O2/kg")


@unit_aware(UNITS, "dimensionless")
def Sc_eyring_O2(gas, T, S):
    D0 = pQ(0.04286, "cm^2/s") * np.exp(-pQ(18.70, "kJ/mol") / (MGC * T.to("K")))
    return calc_kinvisc(T, S) / (D0 * (1 - 0.049 * S / pQ(35.5, "permille")))


# the solubility of argon as a user would write it, with its analytic derivatives
A = dict(GASES["Ar"].solubility[0].coeffs)


@unit_aware(UNITS, "mol_g/kg")
def argon(gas, T, S):
    x = T.to("K") / K100
    s = S / pQ(1, "permille")
    return pQ(1, f"mol_{gas}/kg") * np.exp(
        A["A0"] + A["AR"] / x + A["AL"] * np.log(x) + A["A1"] * x
        + s * (A["B0"] + A["B1"] * x + A["B2"] * x**2) + A["C0"] * s**2
    )  # fmt: skip


@unit_aware(UNITS, "mol_g/kg/K")
def argon_dT(gas, T, S):
    x = T.to("K") / K100
    s = S / pQ(1, "permille")
    slope = -A["AR"] / x**2 + A["AL"] / x + A["A1"] + s * (A["B1"] + 2 * A["B2"] * x)
    return argon(gas, T, S) * slope / K100


@unit_aware(UNITS, "mol_g/kg/permille")
def argon_dS(gas, T, S):
    x = T.to("K") / K100
    s = S / pQ(1, "permille")
    slope = A["B0"] + A["B1"] * x + A["B2"] * x**2 + 2 * s * A["C0"]
    return argon(gas, T, S) * slope / pQ(1, "permille")


@pytest.fixture(scope="module")
def O2():
    return add_gas("O2", 31.998, 0.2095, solubility=[garcia_gordon], schmidt=[EYRING_O2])


@pytest.fixture(scope="module")
def argons():
    ar = GASES["Ar"]
    add_gas(
        "ArNum",
        molar_mass=39.948,
        abundance=ar.abundance.magnitude,
        solubility=[argon],
        schmidt=ar.schmidt,
        ice_fractionation=ar.ice_fractionation,
    )


def test_O2_solubility(O2):
    # check value of Garcia & Gordon 1992 (their coefficients for Benson & Krause)
    assert gas.calc_Cstar("O2", 10, 35).to("umol_O2/kg").magnitude == approx(
        274.610, abs=1e-3
    )


def test_O2_data(O2):
    assert O2.solubility[0].form == "garcia_gordon"
    assert O2.solubility[0].coeffs == {}
    assert O2.sources["solubility"] == ["Garcia & Gordon 1992, fit to Benson & Krause"]


def test_O2_in_models(O2):
    T = np.linspace(0, 30, 4)
    ce = builtin_models.ce("O2", T, 35, 1, 1e-3, 0.3)
    assert ce.units == pQ(1, "mol_O2/kg").units
    assert np.all(ce > gas.calc_Ceq("O2", T, 35, 1))

    tracers = ["Ne", "Ar", "Xe", "O2"]
    obs = np.array([builtin_models.ua(g, 12, 0, 1, 2e-3).magnitude for g in tracers])
    fit = builtin_models.ua_model.fit(
        {"S": 0, "p": 1}, {"T": 5, "A": 0}, tracers, obs, 0.01 * obs
    )
    assert fit.params["T"].value == approx(12)
    assert fit.params["A"].value == approx(2e-3)


def test_schmidt_function(O2):
    add_gas("O2fn", 31.998, 0.2095, schmidt=[Sc_eyring_O2])
    T = np.linspace(0, 30, 4)
    result, expected = gas.calc_Sc("O2fn", T, 35), gas.calc_Sc("O2", T, 35)
    assert result.magnitude == approx(expected.magnitude, rel=1e-12)
    assert GASES["O2fn"].schmidt[0].source is None  # no docstring


@pytest.mark.parametrize("S", [0, 20, 35])
@pytest.mark.parametrize(
    "function", [gas.calc_Ceq, gas.calc_dCeq_dT, gas.calc_dCeq_dS, gas.calc_dCeq_dp]
)
def test_numerical_derivatives(argons, function, S):
    # against the exact ones, which PAGOS uses for Ar
    T = np.linspace(0, 35, 8)
    result, expected = function("ArNum", T, S, 0.98), function("Ar", T, S, 0.98)
    assert result.magnitude == approx(expected.magnitude, rel=1e-6)


def test_numerical_derivatives_in_qs_dwarf(argons):
    args = (4, 0, 35, 1, 1e-4, 0.1)
    result = builtin_models.qs_dwarf("ArNum", *args)
    expected = builtin_models.qs_dwarf("Ar", *args)
    assert result.magnitude == approx(expected.magnitude, rel=1e-6)


def test_no_negative_salinity():
    @unit_aware(UNITS, "mol_g/kg")
    def with_root(gas, T, S):
        return pQ(1e-5, f"mol_{gas}/kg") * (1 - 0.01 * np.sqrt(S / pQ(1, "permille")))

    add_gas("Root", 10, 1e-6, solubility=[with_root])
    assert np.isfinite(gas.calc_dCstar_dS("Root", 10, 0).magnitude)


def test_analytic_derivatives():
    # recognisably different from the numerical derivatives: twice as large
    @unit_aware(UNITS, "mol_g/kg/K")
    def double_dT(gas, T, S):
        return 2 * argon_dT(gas, T, S)

    add_gas("ArDT", 39.948, 0.00934, solubility=[SolubilityForm(argon_own, double_dT)])
    args = (np.linspace(0, 30, 4), 35)
    expected = gas.calc_dCstar_dT("Ar", *args).magnitude
    assert gas.calc_dCstar_dT("ArDT", *args).magnitude == approx(2 * expected)
    # left out: numerical
    expected = gas.calc_dCstar_dS("Ar", *args).magnitude
    assert gas.calc_dCstar_dS("ArDT", *args).magnitude == approx(expected, rel=1e-6)


@unit_aware(UNITS, "mol_g/kg")
def argon_own(gas, T, S):
    return argon(gas, T, S)


@unit_aware(UNITS, "mol_g/kg")
def argon_both(gas, T, S):
    return argon(gas, T, S)


def test_both_analytic_derivatives():
    form = SolubilityForm(argon_both, dCstar_dT=argon_dT, dCstar_dS=argon_dS)
    add_gas("ArBoth", 39.948, 0.00934, solubility=[form])
    for function in (gas.calc_dCeq_dT, gas.calc_dCeq_dS):
        result, expected = function("ArBoth", 10, 35, 1), function("Ar", 10, 35, 1)
        assert result.magnitude == approx(expected.magnitude, rel=1e-12)


def test_other_units():
    # PAGOS converts what goes into and comes out of the function
    @unit_aware({"gas": None, "T": "K", "S": "g/kg"}, "umol_g/kg")
    def argon_kelvin(gas, T, S):
        return argon(gas, T, S)

    add_gas("ArK", 39.948, 0.00934, solubility=[argon_kelvin])
    for function in (gas.calc_Cstar, gas.calc_dCstar_dT, gas.calc_dCstar_dS):
        result, expected = function("ArK", 10, 35), function("Ar", 10, 35)
        assert result.magnitude == approx(expected.magnitude, rel=1e-6)
        fast = function.fast("ArK", 10.0, 35.0)
        assert fast == approx(expected.magnitude, rel=1e-6)


def test_ab_is_ignored_with_a_warning(O2):
    with pytest.warns(UserWarning, match="not implemented for the solubility of O2"):
        result = gas.calc_Cstar("O2", 10, 35, ab=0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert result == gas.calc_Cstar("O2", 10, 35)


def test_second_method_is_not_used():
    add_gas("ArTwo", 39.948, 0.00934, solubility=[*GASES["Ar"].solubility, argon])
    assert gas.calc_Cstar("ArTwo", 10, 35).magnitude == (
        gas.calc_Cstar("Ar", 10, 35).magnitude
    )
    assert GASES["ArTwo"].solubility[-1].form == "argon"


def cell():
    # a new function with the same name each time, as when a notebook cell is run again
    @unit_aware({"gas": None, "T": "K", "S": "g/kg"}, "umol_g/kg")
    def my_function(gas, T, S):
        return argon(gas, T, S)

    return my_function


def corrected_cell():
    @unit_aware({"gas": None, "T": "K", "S": "g/kg"}, "umol_g/kg")
    def my_function(gas, T, S):
        return 1.001 * argon(gas, T, S)

    return my_function


def test_adding_twice():
    first = add_gas("Again", 10, 1e-6, solubility=[cell()])
    assert add_gas("Again", 10, 1e-6, solubility=[cell()]) is first
    before = gas.calc_Cstar("Again", 10, 35)
    with pytest.raises(ValueError, match="already has a gas 'Again' with other data"):
        add_gas("Again", 10, 1e-6, solubility=[corrected_cell()])
    # analytic instead of numerical derivatives: other results, if they are different
    form = SolubilityForm(cell(), dCstar_dS=double_dS)
    with pytest.raises(ValueError, match="already has a gas 'Again' with other data"):
        add_gas("Again", 10, 1e-6, solubility=[form])
    assert gas.calc_Cstar("Again", 10, 35) == before


def test_same_function_name_for_two_gases():
    add_gas("First", 10, 1e-6, solubility=[cell()])
    add_gas("Second", 10, 1e-6, solubility=[corrected_cell()])
    first, second = gas.calc_Cstar("First", 10, 35), gas.calc_Cstar("Second", 10, 35)
    assert second.magnitude == approx(1.001 * first.magnitude)


@unit_aware(UNITS, "mol_g/kg/permille")
def double_dS(gas, T, S):
    return 2 * argon_dS(gas, T, S)


@unit_aware(UNITS, "mol_g/kg")
def with_mc(gas, T, S):
    return mc(0.01)(argon(gas, T, S))


@unit_aware({"gas": None, "T": "degC"}, "mol_g/kg")
def without_S(gas, T):
    return pQ(1e-5, f"mol_{gas}/kg")


@unit_aware(UNITS, "mol_g/L")
def per_litre(gas, T, S):
    return pQ(1e-5, f"mol_{gas}/L")


@unit_aware({"gas": None, "S": "permille", "T": "degC"}, "mol_g/kg")
def swapped(gas, S, T):
    return pQ(1e-5, f"mol_{gas}/kg")


def undecorated(gas, T, S):
    return pQ(1e-5, f"mol_{gas}/kg")


@pytest.mark.parametrize(
    "solubility, error, match",
    [
        (argon, TypeError, "list of CalcMethods or functions"),
        ([undecorated], TypeError, r'@unit_aware\(\{.*\}, "mol_g/kg"\)'),
        ([without_S], TypeError, "too many positional arguments"),
        ([swapped], Exception, "the input S of swapped"),
        ([with_mc], ValueError, "uses mc"),
        ([per_litre], Exception, "[Cc]annot (be )?convert"),
        ([SolubilityForm(argon, argon)], Exception, "[Cc]annot (be )?convert"),
        ([SolubilityForm(argon, undecorated)], TypeError, '"mol_g/kg/K"'),
        ([SolubilityForm(argon, 3)], TypeError, "needs the units of 3"),
    ],
)
def test_mistakes_add_nothing(solubility, error, match):
    with pytest.raises(error, match=match):
        add_gas("WrongFn", 10, 1e-6, solubility=solubility)
    assert "WrongFn" not in GASES
    assert "WrongFn" not in gas.SOLUBILITY


def test_correcting_a_mistake():
    with pytest.raises(Exception, match="[Cc]annot (be )?convert"):
        add_gas("Fixable", 10, 1e-6, solubility=[per_litre])
    # the units already exist, so the molar mass can no longer change
    with pytest.raises(ValueError, match="Restart Python"):
        add_gas("Fixable", 11, 1e-6)
    add_gas("Fixable", 10, 1e-6, solubility=[argon])
    assert pQ(1, "mol_Fixable").to("g_Fixable").magnitude == approx(10)
