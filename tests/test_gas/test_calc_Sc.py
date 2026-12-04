from pytest import approx

from pagos.new_gas import calc_Sc
from pagos.new_units import pQ

# reference value: Sc of He at 15 degC and 20 permille
SC_HE_15_20 = 193.58579233493526


def assert_is_reference_Sc(result):
    """Sc is dimensionless, and equal to the reference value up to floating-point
    rounding (the rewritten code may do the arithmetic in a different order)."""
    assert result.units == pQ(1, "dimensionless").units
    assert result.magnitude == approx(SC_HE_15_20)


def test_calc_Sc_with_float_args():
    assert_is_reference_Sc(calc_Sc("He", T=15, S=20))


def test_calc_Sc_with_quantity_args():
    assert_is_reference_Sc(calc_Sc("He", T=pQ(15, "degC"), S=pQ(20, "g/kg")))


def test_calc_Sc_with_mixed_args():
    assert_is_reference_Sc(calc_Sc("He", T=15, S=pQ(20, "g/kg")))
    assert_is_reference_Sc(calc_Sc("He", T=pQ(15, "degC"), S=20))
