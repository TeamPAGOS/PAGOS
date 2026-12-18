from pint.testing import assert_allclose, assert_equal

from pagos.gas import calc_Cstar
from pagos.units import pQ


def test_calc_Cstar_with_float_args():
    assert_allclose(
        calc_Cstar("He", T=15, S=20),
        pQ(1.8580524797612681e-09, "mol_He / kg"),
        rtol=1e-12,
    )


def test_calc_Cstar_with_quantity_args():
    assert_allclose(
        calc_Cstar("He", T=pQ(15, "degC"), S=pQ(20, "g/kg")),
        pQ(1.8580524797612681e-09, "mol_He / kg"),
        rtol=1e-12,
    )


def test_calc_Cstar_with_mixed_args():
    assert_allclose(
        calc_Cstar("He", T=15, S=pQ(20, "g/kg")),
        pQ(1.8580524797612681e-09, "mol_He / kg"),
        rtol=1e-12,
    )
    assert_allclose(
        calc_Cstar("He", T=pQ(15, "degC"), S=20),
        pQ(1.8580524797612681e-09, "mol_He / kg"),
        rtol=1e-12,
    )


if __name__ == "__main__":
    test_calc_Cstar_with_float_args()
