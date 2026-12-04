from numpy.testing import assert_allclose

from pagos.water import (
    calc_dens,
    calc_dens_Sderiv,
    calc_dens_Tderiv,
    calc_kinvisc,
    calc_vappres,
    calc_vappres_Tderiv,
)


def test_calc_dens():
    rho = calc_dens(20, 20)
    assert_allclose(rho, 1013.361992394515)


def test_calc_dens_Sderiv():
    drhodS = calc_dens_Sderiv(20, 20)
    assert_allclose(drhodS, 0.7577394559086271)


def test_calc_dens_Tderiv():
    drhodT = calc_dens_Tderiv(20, 20)
    assert_allclose(drhodT, -0.24004752043855768)


def test_calc_vappres():
    pv = calc_vappres(20)
    assert_allclose(pv, 23.368677427751695)


def test_calc_vappres_Tderiv():
    dpv_dT = calc_vappres_Tderiv(20)
    assert_allclose(dpv_dT, 1.4470971600899605)


def test_calc_kinvisc():
    nu = calc_kinvisc(20, 20)
    assert_allclose(nu, 1.0289999429800068e-06)


if __name__ == "__main__":
    test_calc_dens()
    test_calc_dens_Sderiv()
    test_calc_dens_Tderiv()
    test_calc_vappres()
    test_calc_vappres_Tderiv()
    test_calc_kinvisc()
