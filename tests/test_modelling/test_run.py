from pint import DimensionalityError
from pint.testing import assert_allclose
from pytest import approx, raises

from pagos.gas import abn, calc_Ceq
from pagos.modelling import TracerModel
from pagos.units import pQ


# example model: unfractionated excess air model
def ua(gas, T, S, p, A):
    ceq = calc_Ceq(gas, T, S, p)
    excess_air = A * abn(gas)
    return ceq + excess_air


ua_model = TracerModel(
    model_function=ua,
    default_units_in={"T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"},
    default_units_out="mol_g/kg",
)

# the same model without units: nothing is converted
ua_model_without_units = TracerModel(ua, None, None)


# Results, in default units. The expected values come from the old (Pint) system.
# assert_allclose compares quantities: the units may differ if they are convertible.


def test_run_He():
    _He = ua_model.run("He", 10, 15, 0.96, 1e-5)
    assert_allclose(_He, pQ(4.2960382728408675e-08, "ccSTP_He/g"))


def test_run_Ne():
    _Ne = ua_model.run("Ne", 10, 15, 0.96, 1e-5)
    assert_allclose(_Ne, pQ(1.8238645918147615e-07, "ccSTP_Ne/g"))


def test_run_Ar():
    _Ar = ua_model.run("Ar", 10, 15, 0.96, 1e-5)
    assert_allclose(_Ar, pQ(0.0003382038335337283, "ccSTP_Ar/g"))


def test_run_Kr():
    _Kr = ua_model.run("Kr", 10, 15, 0.96, 1e-5)
    assert_allclose(_Kr, pQ(7.880187855334792e-08, "ccSTP_Kr/g"))


def test_run_Xe():
    _Xe = ua_model.run("Xe", 10, 15, 0.96, 1e-5)
    assert_allclose(_Xe, pQ(1.1371187264911829e-08, "ccSTP_Xe/g"))


# units_in, units_out and quantities as arguments

He_in_default_units = ua_model.run("He", 10, 15, 0.96, 1e-5)


def test_run_returns_default_units_out():
    assert He_in_default_units.units == pQ(1, "mol_He/kg").units


def test_run_with_units_out():
    _He = ua_model.run("He", 10, 15, 0.96, 1e-5, units_out="ccSTP_g/g")
    # assert_allclose alone would also pass without conversion, hence the units check
    assert _He.units == pQ(1, "ccSTP_He/g").units
    assert_allclose(_He, He_in_default_units)


def test_run_with_units_in():
    # 283.15 K = 10 °C, 972.72 hPa = 0.96 atm
    _He = ua_model.run("He", 283.15, 15, 972.72, 1e-5, units_in={"T": "K", "p": "hPa"})
    assert_allclose(_He, He_in_default_units)


def test_run_with_units_in_for_keyword_arguments():
    _He = ua_model.run("He", T=283.15, S=15, p=0.96, A=1e-5, units_in={"T": "K"})
    assert_allclose(_He, He_in_default_units)


def test_run_with_quantity_arguments():
    _He = ua_model.run("He", pQ(283.15, "K"), 15, pQ(972.72, "hPa"), 1e-5)
    assert_allclose(_He, He_in_default_units)


def test_run_with_units_in_for_an_argument_with_units_raises():
    with raises(ValueError, match="already has units"):
        ua_model.run("He", pQ(283.15, "K"), 15, 0.96, 1e-5, units_in={"T": "K"})


def test_run_with_units_in_for_an_unknown_parameter_raises():
    with raises(ValueError, match="not a parameter"):
        ua_model.run("He", 10, 15, 0.96, 1e-5, units_in={"X": "K"})


# a model without units


def test_run_without_units_returns_a_bare_number():
    _He = ua_model_without_units.run("He", 10, 15, 0.96, 1e-5)
    assert not hasattr(_He, "units")
    assert _He == approx(He_in_default_units.magnitude)


def return_T(gas, T):
    return T


def test_run_without_units_attaches_units_in():
    # PAGOS ignores the units of T (None), so the quantity is passed as it is
    model = TracerModel(return_T, None, None)
    assert_allclose(model.run("He", 283.15, units_in={"T": "K"}), pQ(283.15, "K"))


def test_run_without_units_with_wrong_arithmetic_raises():
    # T arrives in kelvin, which ua's arithmetic cannot handle without units
    with raises(DimensionalityError):
        ua_model_without_units.run("He", 283.15, 15, 0.96, 1e-5, units_in={"T": "K"})
