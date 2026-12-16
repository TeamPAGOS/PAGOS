"""
Functions for calculating the properties of water
"""

from __future__ import annotations

import ast
import inspect

from pagos.constants import (
    DYCK_PESCHKE_95_COEFFS,
    GILL_82_COEFFS,
    SHARQAWY_10_COEFFS,
)
from pagos.core import unit_aware, unit_lookup
from pagos.units import pQ


@unit_lookup(
    [
        "kg/m^3",
        "kg/m^3/K",
        "kg/m^3/K^2",
        "kg/m^3/K^3",
        "kg/m^3/K^4",
        "kg/m^3/K^5",
        "kg/m^3/permille",
        "kg/m^3/permille/K",
        "kg/m^3/permille/K^2",
        "kg/m^3/permille/K^3",
        "kg/m^3/permille/K^4",
        "kg/m^3/permille^(3/2)",
        "kg/m^3/permille^(3/2)/K",
        "kg/m^3/permille^(3/2)/K^2",
        "kg/m^3/permille^2",
    ],
)
def get_G82_coeffs():
    return [v for v in GILL_82_COEFFS.values()]


@unit_lookup(
    [
        "kg/m/s",
        "kg/m/s",
        "delta_degC^-2",
        "delta_degC",
        "delta_degC^-1",
        "delta_degC^-2",
        "delta_degC^-1",
        "delta_degC^-2",
    ],
)
def get_S10_coeffs():
    return [v for v in SHARQAWY_10_COEFFS.values()]


@unit_aware({"T": "degC", "S": "permille"}, "kg/m^3")
def calc_dens(T: float, S: float) -> float:
    """Calculate density of seawater at a given temperature and salinity, according to Gill 1982.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — kg/m³

    Args:
        T (float): Temperature
        S (float): Salinity

    Returns:
        float: Calculated density
    """

    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, c0, c1, c2, d0 = get_G82_coeffs()
    rho0 = a0 + a1 * T + a2 * T**2 + a3 * T**3 + a4 * T**4 + a5 * T**5

    rho = (
        rho0
        + S * (b0 + b1 * T + b2 * T**2 + b3 * T**3 + b4 * T**4)
        + (S ** (3 / 2)) * (c0 + c1 * T + c2 * T**2)
        + d0 * S**2
    )
    return rho


@unit_aware({"T": "degC"}, "mbar")
def calc_vappres(T: float) -> float:
    """Calculate water vapour pressure over seawater at given temperature, according to Dyck and Peschke 1995.

    ## Units
        **default units in** — `T`:°C
        **default units out** — mbar

    Args:
        T (float): Temperature

    Returns:
        float: Calculated water vapour pressure
    """
    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    p0, c = DYCK_PESCHKE_95_COEFFS["p0"], DYCK_PESCHKE_95_COEFFS["c"]
    pv = p0 * 10 ** ((7.567 * T) / (T + c))
    return pv


@unit_aware({"T": "degC", "S": "permille"}, "m^2/s")
def calc_kinvisc(T: float, S: float) -> float:
    """Calculate kinematic viscosity of seawater at given temperature and salinity, according to Sharqawy 2010.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — m²/s

    Args:
        T (float | PAGOSQuantity): Temperature
        S (float | PAGOSQuantity): Salinity

    Returns:
        PAGOSQuantity: Kinematic viscosity
    """
    m0, m1, m2, m3, a1, a2, b1, b2 = get_S10_coeffs()
    # Density of the water
    rho = calc_dens(T, S)  # kg/m3
    # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint). A new name, not T = ...:
    # the rewriter gives a name one set of units, so T in calc_dens(T, S) would change
    dT = T - pQ(0, "degC")
    # Adapt salinity to reference composition salinity (Sharqawy 2010)
    S_R = 1.00472 * S
    # Viscosity calculated following Sharqawy 2010
    mu_fw = m0 + m1 / (m2 * (dT + m3) ** 2 - 91.296)  # would need ITS-90 as temperature
    A = 1.541 + a1 * dT - a2 * dT**2
    B = 7.974 - b1 * dT + b2 * dT**2
    # saltwater dynamic viscosity
    mu_sw = mu_fw * (1 + A * S_R + B * S_R**2)  # kg/m/s
    # saltwater kinematic viscosity
    nu_sw = mu_sw / rho
    return nu_sw


@unit_aware({"T": "degC", "S": "permille"}, "kg/m^3/K")
def calc_dens_Tderiv(T: float, S: float) -> float:
    """Calculate temperature-derivative of the density (dρ/dT) of seawater at given temperature and salinity, according to Gill 1982.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — kg/m³/K

    Args:
        T (float | PAGOSQuantity): Temperature
        S (float | PAGOSQuantity): Salinity

    Returns:
        PAGOSQuantity: Calculated dρ/dT
    """
    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, c0, c1, c2, d0 = get_G82_coeffs()
    drhodT = (
        a1
        + 2 * a2 * T
        + 3 * a3 * T**2
        + 4 * a4 * T**3
        + 5 * a5 * T**4
        + S * (b1 + 2 * b2 * T + 3 * b3 * T**2 + 4 * b4 * T**3)
        + S ** (3 / 2) * (c1 + 2 * c2 * T)
    )
    return drhodT


@unit_aware({"T": "degC", "S": "permille"}, "kg/m^3/permille")
def calc_dens_Sderiv(T: float, S: float) -> float:
    """Calculate salinity-derivative of the density (dρ/dS) of seawater at given temperature and salinity, according to Gill 1982.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — kg/m³/permille

    Args:
        T (float | PAGOSQuantity): Temperature
        S (float | PAGOSQuantity): Salinity

    Returns:
        PAGOSQuantity: Calculated dρ/dS
    """
    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, c0, c1, c2, d0 = get_G82_coeffs()
    drhodS = (
        b0
        + b1 * T
        + b2 * T**2
        + b3 * T**3
        + b4 * T**4
        + 3 / 2 * S ** (1 / 2) * (c0 + c1 * T + c2 * T**2)
        + 2 * d0 * S
    )
    return drhodS


@unit_aware({"T": "degC"}, "mbar/K")
def calc_vappres_Tderiv(T: float) -> float:
    """Calculate temperature-derivative of water vapour pressure (de/dT) over seawater at given temperature, according to Dyck and Peschke 1995.

    ## Units
        **default units in** — `T`:°C
        **default units out** — mbar/K

    Args:
        T (float): Temperature

    Returns:
        float: Calculated de/dT
    """

    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    p0, c = DYCK_PESCHKE_95_COEFFS["p0"], DYCK_PESCHKE_95_COEFFS["c"]
    pv = p0 * 10 ** ((7.567 * T) / (T + c))
    dpv_dT = 17.423661398685947 * pv * c / (T + c) ** 2
    return dpv_dT
