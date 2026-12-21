import numpy as np
from pytest import approx

from pagos.gas import (
    calc_Ceq,
    calc_Cstar,
    calc_dCeq_dp,
    calc_dCeq_dS,
    calc_dCeq_dT,
    calc_dCstar_dS,
    calc_dCstar_dT,
    calc_Sc,
)
from pagos.units import pQ
from pagos.water import calc_vappres

# CO2 mole fraction used in these tests, passed explicitly so that the tests do not
# depend on the default abundance in gases.json
AB = 420e-6


def F_weissprice80(t, S):
    """Weiss and Price 1980 solubility function F for CO2 (mol/kg/atm), written out
    here independently of constants.py. t in degC, S in permille."""
    TN = (t + 273.15) / 100
    return np.exp(
        -162.8301
        + 218.2968 / TN
        + 90.9241 * np.log(TN)
        - 1.47696 * TN**2
        + S * (0.025695 - 0.025225 * TN + 0.0049867 * TN**2)
    )


def K0_weiss74(t, S):
    """Weiss 1974 solubility coefficient K0 for CO2 (mol/kg/atm of CO2 fugacity).
    t in degC, S in permille."""
    TN = (t + 273.15) / 100
    return np.exp(
        -60.2409
        + 93.4517 / TN
        + 23.3585 * np.log(TN)
        + S * (0.023517 - 0.023656 * TN + 0.0047036 * TN**2)
    )


def test_CO2_Cstar_is_F_times_abundance():
    for t, S in [(0, 0), (10, 20), (25, 35)]:
        Cstar = calc_Cstar("CO2", T=t, S=S, ab=AB)
        assert Cstar.units == pQ(1, "mol_CO2/kg").units
        assert Cstar.magnitude == approx(F_weissprice80(t, S) * AB, rel=1e-12)


def test_CO2_Cstar_agrees_with_Weiss74():
    # F is per atm of moist air, K0 per atm of CO2: F ~ K0 * (1 atm - e_w). They
    # differ only by the fugacity correction (< 1 %).
    for t, S in [(0, 0), (10, 20), (25, 35)]:
        e_w = calc_vappres(t).to("atm").magnitude
        F = calc_Cstar("CO2", T=t, S=S, ab=AB).magnitude / AB
        assert F == approx(K0_weiss74(t, S) * (1 - e_w), rel=1e-2)


def test_CO2_default_abundance_is_420ppm():
    assert calc_Cstar("CO2", T=10, S=20).magnitude == approx(
        calc_Cstar("CO2", T=10, S=20, ab=AB).magnitude, rel=1e-12
    )


def central_difference(f, x, h=1e-4):
    return (f(x + h) - f(x - h)) / (2 * h)


def test_CO2_Cstar_derivatives_match_finite_differences():
    T, S = 10, 20
    dT = central_difference(lambda x: calc_Cstar("CO2", x, S, AB).magnitude, T)
    dS = central_difference(lambda x: calc_Cstar("CO2", T, x, AB).magnitude, S)
    assert calc_dCstar_dT("CO2", T, S, AB).magnitude == approx(dT, rel=1e-6)
    assert calc_dCstar_dS("CO2", T, S, AB).magnitude == approx(dS, rel=1e-6)


def test_CO2_Ceq_derivatives_match_finite_differences():
    T, S, p = 10, 20, 0.9
    dT = central_difference(lambda x: calc_Ceq("CO2", x, S, p, AB).magnitude, T)
    dS = central_difference(lambda x: calc_Ceq("CO2", T, x, p, AB).magnitude, S)
    dp = central_difference(lambda x: calc_Ceq("CO2", T, S, x, AB).magnitude, p)
    assert calc_dCeq_dT("CO2", T, S, p, AB).magnitude == approx(dT, rel=1e-6)
    assert calc_dCeq_dS("CO2", T, S, p, AB).magnitude == approx(dS, rel=1e-6)
    assert calc_dCeq_dp("CO2", T, S, p, AB).magnitude == approx(dp, rel=1e-6)


def test_CO2_Sc_freshwater_20C_is_600():
    # Sc = 600 for CO2 in freshwater at 20 degC is the usual reference point for
    # gas transfer velocities
    assert calc_Sc("CO2", T=20, S=0).magnitude == approx(600, rel=2e-3)


def test_CO2_unit_conversions():
    assert pQ(1, "mol_CO2").to("g_CO2").magnitude == approx(44.0095)
    assert pQ(1, "mol_CO2").to("ccSTP_CO2").magnitude == approx(22263)
