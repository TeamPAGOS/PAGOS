from pint.testing import assert_allclose, assert_equal

from pagos.new_gas import calc_Cstar
from pagos.new_units import pQ
from pagos.visast_util import visualise


def test_calc_Cstar_with_float_args():
    assert calc_Cstar("He", T=15, S=20) == pQ(1.8580524797612681e-09, "mol_He / kg")


def test_calc_Cstar_with_quantity_args():
    assert calc_Cstar("He", T=pQ(15, "degC"), S=pQ(20, "g/kg")) == pQ(
        1.8580524797612681e-09, "mol_He / kg"
    )


def test_calc_Cstar_with_mixed_args():
    assert calc_Cstar("He", T=15, S=pQ(20, "g/kg")) == pQ(
        1.8580524797612681e-09, "mol_He / kg"
    )
    assert calc_Cstar("He", T=pQ(15, "degC"), S=20) == pQ(
        1.8580524797612681e-09, "mol_He / kg"
    )


if __name__ == "__main__":
    test_calc_Cstar_with_float_args()
    # calc_Cstar is gas-dependent: its He version only exists after a call with "He"
    visualise.graph(calc_Cstar.fast.specialised["He"].ast)
