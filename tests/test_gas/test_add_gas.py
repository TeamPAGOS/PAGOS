"""Adding gases with add_gas. The gases stay in PAGOS for the rest of the test run."""

import numpy as np
import pytest
from pytest import approx

from pagos import GASES, CalcMethod, Constant, add_gas, builtin_models, gas, pQ
from pagos.exceptions import UnknownGasError
from pagos.units import gas_names
from pagos.water import calc_dens, calc_vappres

CO2 = GASES["CO2"]
CO2_DATA = {
    "molar_mass": 44.0095,
    "molar_volume": 22263,
    "abundance": 4.2e-4,
    "solubility": list(CO2.solubility),
    "schmidt": list(CO2.schmidt),
}
CUBIC_T = {"A": 2055.6, "B": 137.11, "C": 4.3173, "D": 0.054350}


@pytest.fixture(scope="module")
def copy():
    # a copy of CO2 under another name must behave exactly like CO2
    return add_gas("CO2copy", **CO2_DATA, ice_fractionation=[Constant(0.5, "test")])


@pytest.mark.parametrize(
    "function, args",
    [
        (gas.calc_Cstar, (10, 35)),
        (gas.calc_Ceq, (np.linspace(0, 30, 7), 35, 0.98)),
        (gas.calc_dCeq_dT, (10, 35, 0.98)),
        (gas.calc_dCeq_dS, (10, 35, 0.98)),
        (gas.calc_dCeq_dp, (10, 35, 0.98)),
        (gas.calc_Sc, (10, 35)),
        (gas.abn, ()),
        (gas.molmass, ()),
        (gas.molvol, ()),
        (builtin_models.ua, (10, 0, 1, 1e-4)),
        (builtin_models.pr, (10, 0, 1, 1e-4, 0.3, 0.5)),
        (builtin_models.pd, (10, 0, 1, 1e-4, 0.3, 0.5)),
        (builtin_models.od, (10, 0, 1, 1e-4, 1.1)),
        (builtin_models.ce, (10, 0, 1, 1e-4, 0.3)),
    ],
)
def test_same_results_as_the_original(copy, function, args):
    result, expected = function("CO2copy", *args), function("CO2", *args)
    assert np.all(result.magnitude == expected.magnitude)
    assert str(result.units) == str(expected.units).replace("CO2", "CO2copy")
    assert np.all(function.fast("CO2copy", *args) == function.fast("CO2", *args))


def test_units(copy):
    amount = pQ(2, "mol_CO2copy")
    assert amount.units.gas == "CO2copy"
    assert amount.to("g_CO2copy").magnitude == approx(2 * 44.0095)
    assert amount.to("ccSTP_g").magnitude == approx(2 * 22263)
    assert pQ(1, "g_g").to("mol_g").of("CO2copy").magnitude == approx(1 / 44.0095)


def test_ice_fractionation(copy):
    assert gas.get_ice_frac_coeff("CO2copy") == pQ(0.5, "dimensionless")
    assert builtin_models.dwarf("CO2copy", 0, 35, 1, 1e-4, 0.1).magnitude > 0


def test_fit(copy):
    tracers = ["Ne", "Ar", "Xe", "CO2copy"]
    obs = np.array([builtin_models.ua(g, 12, 0, 1, 2e-3).magnitude for g in tracers])
    fit = builtin_models.ua_model.fit(
        {"S": 0, "p": 1}, {"T": 5, "A": 0}, tracers, obs, 0.01 * obs
    )
    assert fit.params["T"].value == approx(12)
    assert fit.params["A"].value == approx(2e-3)


@pytest.mark.parametrize(
    "T, S, K0",  # Weiss & Price 1980, Table I: measured solubility in mol/L/atm
    [(10.00, 0, 4.017e-2), (30.20, 0, 2.156e-2), (10.04, 36.13, 3.273e-2)],
)
def test_N2O_matches_measurements(T, S, K0):
    add_gas(
        "N2O",
        molar_mass=44.013,
        molar_volume=22252,
        abundance=335e-9,
        solubility=[
            CalcMethod(
                "vantHoffQuad_SLin",
                {
                    "a1": -168.2459, "a2": 226.0894, "a3": 93.2817, "a4": -1.48693,
                    "b1": -0.060361, "b2": 0.033765, "b3": -0.0051862,
                },
                "Weiss & Price 1980",
            )
        ],
        schmidt=[CalcMethod("cubic_T", CUBIC_T, "Wanninkhof 1992")],
    )  # fmt: skip
    # C* = K0 * (1 atm - pH2O) * abundance * (correction for non-ideal behaviour)
    T_K = T + 273.15
    non_ideal = np.exp(-9.4563 / T_K + 0.04739 - 6.427e-5 * T_K)  # their eq. 11
    dry = 1 - calc_vappres(T).to("atm").magnitude
    expected = K0 * dry * non_ideal * 335e-9
    per_litre = (gas.calc_Cstar("N2O", T, S) * calc_dens(T, S)).to("mol_N2O/L")
    assert per_litre.magnitude == approx(expected, rel=5e-3)


def test_gas_with_only_the_required_data():
    add_gas("Bare", molar_mass=10, abundance=1e-6)
    assert gas.molmass("Bare").magnitude == 10
    # the molar volume of an ideal gas
    assert gas.molvol("Bare").magnitude == 22414
    assert pQ(1, "mol_Bare").to("ccSTP_Bare").magnitude == approx(22414)
    with pytest.raises(NotImplementedError, match="No solubility calculation"):
        gas.calc_Ceq("Bare", 10, 35, 1)
    with pytest.raises(NotImplementedError, match="No schmidt calculation"):
        gas.calc_Sc("Bare", 10, 35)
    with pytest.raises(NotImplementedError, match="No ice fractionation"):
        gas.get_ice_frac_coeff("Bare")


def test_added_gas_is_read_only():
    coeffs = dict(CUBIC_T)
    method = CalcMethod("cubic_T", coeffs, "test")
    added = add_gas("Fixed", 10, 1e-6, schmidt=[method])
    coeffs["A"] = 1  # the user's own dictionary, not that of the gas
    assert added.schmidt[0].coeffs["A"] == 2055.6
    with pytest.raises(TypeError):
        added.schmidt[0].coeffs["A"] = 1


def test_adding_a_gas_twice(copy):
    ice = [Constant(0.5, "test")]
    assert add_gas("CO2copy", **CO2_DATA, ice_fractionation=ice) is copy
    assert gas_names.count("CO2copy") == 1
    with pytest.raises(ValueError, match="already has a gas 'CO2copy' with other data"):
        add_gas("CO2copy", **CO2_DATA | {"abundance": 2.8e-4}, ice_fractionation=ice)
    with pytest.raises(ValueError, match="already has a gas 'Ar'"):
        add_gas("Ar", **CO2_DATA)


@pytest.mark.parametrize(
    "wrong, error, match",
    [
        ({"name": "N2O!"}, ValueError, "letters and digits"),
        ({"name": "my_gas"}, ValueError, "letters and digits"),
        ({"name": "g"}, ValueError, "letters and digits"),
        ({"molar_mass": -1}, ValueError, "molar_mass must be a positive number in g/m"),
        ({"molar_mass": pQ(44, "g/mol")}, ValueError, "molar_mass"),
        ({"abundance": float("nan")}, ValueError, "abundance"),
        ({"schmidt": CO2.schmidt[0]}, TypeError, "list of CalcMethods"),
        ({"schmidt": [CUBIC_T]}, TypeError, "list of CalcMethods"),
        (
            {"schmidt": [CalcMethod("cubic", CUBIC_T, "test")]},
            ValueError,
            "no schmidt form 'cubic', only eyring, cubic_T",
        ),
        (
            {"schmidt": [CalcMethod("eyring", CUBIC_T, "test")]},
            ValueError,
            "needs the coefficients A, Ea, not A, B, C, D",
        ),
        (
            {"schmidt": [CalcMethod("cubic_T", CUBIC_T | {"A": "2055"}, "test")]},
            TypeError,
            "coefficient A of cubic_T must be a plain number",
        ),
        (
            {"schmidt": [CalcMethod("cubic_T", CUBIC_T, "")]},
            ValueError,
            "needs a source",
        ),
        ({"ice_fractionation": [0.5]}, TypeError, "list of Constants"),
    ],
)
def test_mistakes_add_nothing(wrong, error, match):
    before = list(gas_names)
    with pytest.raises(error, match=match):
        add_gas(**{"name": "Wrong", **CO2_DATA, **wrong})
    assert gas_names == before
    assert list(GASES) == before


# "CFC-12" and "SF 6" cannot be part of the name of a unit
@pytest.mark.parametrize("name", ["Argon", "CFC-12", "SF 6"])
@pytest.mark.parametrize(
    "call",
    [
        lambda name: gas.calc_Ceq(name, 10, 35, 1),
        lambda name: gas.calc_Ceq.fast(name, 10.0, 35.0, 1.0),
        lambda name: gas.calc_Cstar(name, 10, 35),
        lambda name: gas.calc_Sc(name, 10, 35),
        lambda name: gas.abn(name),
        lambda name: gas.get_ice_frac_coeff(name),
        lambda name: GASES[name],
        lambda name: builtin_models.ua(name, 10, 0, 1, 1e-4),
    ],
)
def test_unknown_gas(call, name):
    with pytest.raises(
        UnknownGasError, match=f"does not know the gas '{name}', only He"
    ):
        call(name)
