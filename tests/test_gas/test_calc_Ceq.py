from pint.testing import assert_allclose, assert_equal

from pagos.units import pQ
from pagos.gas import calc_Ceq


def test_calc_Ceq_with_float_args():
    assert_allclose(
        calc_Ceq("He", T=15, S=20, p=0.97),
        pQ(1.8013573277458656e-09, "mol_He / kg"),
        rtol=1e-12,
    )


def test_calc_Ceq_with_quantity_args():
    assert_allclose(
        calc_Ceq("He", T=pQ(15, "degC"), S=pQ(20, "g/kg"), p=0.97),
        pQ(1.8013573277458656e-09, "mol_He / kg"),
        rtol=1e-12,
    )
    assert_allclose(
        calc_Ceq("He", T=pQ(288.15, "K"), S=pQ(2, "percent"), p=0.97),
        pQ(1.8013573277458656e-09, "mol_He / kg"),
        rtol=1e-12,
    )


def test_calc_Ceq_with_mixed_args():
    assert_allclose(
        calc_Ceq("He", T=15, S=pQ(20, "g/kg"), p=0.97),
        pQ(1.8013573277458656e-09, "mol_He / kg"),
        rtol=1e-12,
    )
    assert_allclose(
        calc_Ceq("He", T=pQ(15, "degC"), S=20, p=pQ(982.8525, "mbar")),
        pQ(1.8013573277458656e-09, "mol_He / kg"),
        rtol=1e-12,
    )
