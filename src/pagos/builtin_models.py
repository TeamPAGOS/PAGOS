"""Builtin gas exchange models in PAGOS."""

from __future__ import annotations

import numpy as np

from pagos.core import unit_aware
from pagos.gas import abn, calc_Ceq, calc_Sc, get_ice_frac_coeff, calc_dCeq_dT
from pagos.modelling import TracerModel
from pagos.units import PAGOSQuantity
from pagos.water import calc_kinvisc


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"}, "mol_gas/kg"
)
def ua(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
) -> PAGOSQuantity:
    """Unfractionated excess air (UA) model, typically for groundwater studies.
    * C = Cₑ(T, S, p) + Aχ
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas

    See Jung and Aeschbach 2018 (https://doi.org/10.1016/j.envsoft.2018.02.004) for more details.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air

    Returns:
        PAGOSQuantity: Concentration of gas calculated with the model
    """
    return calc_Ceq(gas, T, S, p) + A * abn(gas)


ua_model = TracerModel(ua)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "FPR": "dimensionless",
        "beta": "dimensionless",
    },
    "mol_gas/kg",
)
def pr(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    FPR: float | PAGOSQuantity,
    beta: float | PAGOSQuantity,
) -> PAGOSQuantity:
    """
    Partial re-equilibration (PR) model, typically for groundwater studies.
    * C = Cₑ(T, S, p) + Aχ·exp(−Fᴾᴿ·(D/Dᶰᵉ)ᵝ)
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * Fᴾᴿ = dimensionless excess air loss parameter
        * D = diffusion coefficient of gas
        * Dᶰᵉ = diffusion coefficient of neon
        * β = exponent in relationship of gas transfer velocity to diffusivity in water

    See Jung and Aeschbach 2018 (https://doi.org/10.1016/j.envsoft.2018.02.004) for more details.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `FPR`: dimensionless, `beta`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        FPR (float | PAGOSQuantity): Dimensionless excess air loss parameter
        beta (float | PAGOSQuantity): Dimenionless exponent in PR model

    Returns:
        PAGOSQuantity: Concentration of gas calculated with the model
    """
    kinvisc = calc_kinvisc(T, S)
    schmidt = calc_Sc(gas, T, S)
    diff = kinvisc / schmidt
    diffNe = kinvisc / calc_Sc("Ne", T, S)
    return calc_Ceq(gas, T, S, p) + A * abn(gas) * np.exp(
        -FPR * (diff / diffNe) ** beta
    )


pr_model = TracerModel(pr)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "FPD": "dimensionless",
        "beta": "dimensionless",
    },
    "mol_gas/kg",
)
def pd(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    FPD: float | PAGOSQuantity,
    beta: float | PAGOSQuantity,
) -> PAGOSQuantity:
    """Partial degassing (PD) model, typically for groundwater studies.
    * C = [Cₑ(T, S, p) + Aχ]·exp(−Fᴾᴰ·(D/Dᶰᵉ)ᵝ)
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * Fᴾᴰ = dimensionless diffusive gas loss parameter
        * D = diffusion coefficient of gas
        * Dᶰᵉ = diffusion coefficient of neon
        * β = exponent in relationship of gas transfer velocity to diffusivity in water

    See Jung and Aeschbach 2018 (https://doi.org/10.1016/j.envsoft.2018.02.004) for more details.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `FPD`: dimensionless, `beta`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        FPD (float | PAGOSQuantity): Dimensionless diffusive gas loss parameter
        beta (float | PAGOSQuantity): Dimensionless exponent in PD model

    Returns:
        PAGOSQuantity: Concentration of gas calculated with the model
    """
    kinvisc = calc_kinvisc(T, S)
    schmidt = calc_Sc(gas, T, S)
    diff = kinvisc / schmidt
    diffNe = kinvisc / calc_Sc("Ne", T, S)
    return (calc_Ceq(gas, T, S, p) + A * abn(gas)) * np.exp(
        -FPD * (diff / diffNe) ** beta
    )


pd_model = TracerModel(pd)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "POD": "dimensionless",
    },
    "mol_gas/kg",
)
def od(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    POD: float | PAGOSQuantity,
) -> PAGOSQuantity:
    """Oxygen depletion (OD) model, typically for groundwater studies.
    * C = Cₑ(T, S, p)·Pᴼᴰ + Aχ
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * Pᴼᴰ = dimensionless pressure increase factor
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas

    See Jung and Aeschbach 2018 (https://doi.org/10.1016/j.envsoft.2018.02.004) for more details.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `POD`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        POD (float | PAGOSQuantity): Pressure increase factor

    Returns:
        PAGOSQuantity: Concentration of gas calculated with the model
    """
    return calc_Ceq(gas, T, S, p) * POD + A * abn(gas)


od_model = TracerModel(od)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "F": "dimensionless",
    },
    "mol_gas/kg",
)
def ce(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    F: float | PAGOSQuantity,
) -> PAGOSQuantity:
    """Closed-system equilibration (CE) model, typically for groundwater studies.
    * C = Cₑ(T, S, p) + (1 − F)·Aχ / (1 + FAχ / Cₑ(T, S, p))
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * F = dimensionless fractionation factor by which the size of the gas phase has changed during re-equilibration
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas

    See Jung and Aeschbach 2018 (https://doi.org/10.1016/j.envsoft.2018.02.004) for more details.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `F`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        F (float | PAGOSQuantity): Dimensionless fractionation factor

    Returns:
        PAGOSQuantity: Concentration of gas calculated with the model
    """
    ceq = calc_Ceq(gas, T, S, p)
    z = abn(gas)
    return ceq + (1 - F) * A * z / (1 + F * A * z / ceq)


ce_model = TracerModel(ce)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "R": "dimensionless",
    },
    "mol_g/kg",
)
def taylor_swif(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    R: float | PAGOSQuantity,
):
    """Taylor_SWIF model from Hubner et al. 2026 (https://doi.org/10.1029/2025JC023940).
    * C = [1 - R(κ - 1)] [Cₑ(T, S, p) + Aχ]
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * R = dimensionless fraction of remaining ice after surface water freezing/melting
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * κ = ice fractionation coefficient of given gas

    Fractionation assumed not to occur on melting.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `R`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        R (float | PAGOSQuantity): Dimensionless remaining ice fraction
    """
    kappa = get_ice_frac_coeff(gas)
    chi = abn(gas)
    ceq = calc_Ceq(gas, T, S, p)
    Lambda = 1 - R * (kappa - 1)
    return Lambda * (ceq + A * chi)


taylor_swif_model = TracerModel(taylor_swif)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "A": "mol/kg",
        "R": "dimensionless",
    },
    "mol_g/kg",
)
def taylor_swift(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    A: float | PAGOSQuantity,
    R: float | PAGOSQuantity,
):
    """Taylor_SWIFT model from Hubner et al. 2026 (https://doi.org/10.1029/2025JC023940).
    * C = [1 - R(κ² - 1)] [Cₑ(T, S, p) + Aχ]
        * Cₑ(T, S, p) = equilibrium concentration at water recharge temperature T, salinity S and air pressure p
        * R = dimensionless fraction of remaining ice after surface water freezing/melting
        * A = excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * κ = ice fractionation coefficient of given gas

    Fractionation occurs on melting, leading to a quadratic kappa-signature.

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `A`: mol/kg, `R`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        A (float | PAGOSQuantity): Excess air
        R (float | PAGOSQuantity): Dimensionless remaining ice fraction
    """
    kappa = get_ice_frac_coeff(gas)
    chi = abn(gas)
    ceq = calc_Ceq(gas, T, S, p)
    Lambda = 1 - R * (kappa**2 - 1)
    return Lambda * (ceq + A * chi)


taylor_swift_model = TracerModel(taylor_swift)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "S": "permille",
        "p": "atm",
        "zeta": "mol/kg",
        "omega": "dimensionless",
    },
    "mol_g/kg",
)
def dwarf(
    gas: str,
    T: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    zeta: float | PAGOSQuantity,
    omega: float | PAGOSQuantity,
):
    """DWARF model from Hubner et al. 2026 (https://doi.org/10.1029/2025JC023940).
    * C = [Cₑ(T, S, p) + ζχ] / [1 + ω(κ - 1)]
        * Cₑ(T, S, p) = equilibrium concentration at water inflow temperature T, salinity S and air pressure p
        * ω = dimensionless freeze-to-flush rate ratio
        * ζ = total excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * κ = ice fractionation coefficient of given gas

    ## Units
        **default units in** — `T`: °C, `S`: ‰, `p`: atm, `zeta`: mol/kg, `omega`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        zeta (float | PAGOSQuantity): Total excess air
        omega (float | PAGOSQuantity): Dimensionless freeze-to-flush rate ratio
    """
    kappa = get_ice_frac_coeff(gas)
    chi = abn(gas)
    ceq = calc_Ceq(gas, T, S, p)
    Lambda = 1 / (1 + omega * (kappa - 1))
    return Lambda * (ceq + zeta * chi)


dwarf_model = TracerModel(dwarf)


@unit_aware(
    {
        "gas": None,
        "T": "degC",
        "T_m": "degC",
        "S": "permille",
        "p": "atm",
        "zeta": "mol/kg",
        "omega": "dimensionless",
    },
    "mol_g/kg",
)
def qs_dwarf(
    gas: str,
    T: float | PAGOSQuantity,
    T_m: float | PAGOSQuantity,
    S: float | PAGOSQuantity,
    p: float | PAGOSQuantity,
    zeta: float | PAGOSQuantity,
    omega: float | PAGOSQuantity,
):
    """QS-DWARF model from Hubner et al. 2026 (https://doi.org/10.1029/2025JC023940).
    * C = [Cₑ(T, S, p) + ζχ] / [1 + ω(κ - 1) + dCₑ/dT (Tₘ - T) / Cₑ(Tₘ, S, p)]
        * Cₑ(T, S, p) = equilibrium concentration at water inflow temperature T, salinity S and air pressure p
        * Cₑ(Tₘ, S, p) = equilibrium concentration at in-situ temperature Tₘ, salinity S and air pressure p
        * dCₑ/dT = derivative of equilibrium concentration, evaluated at Tₘ
        * ω = dimensionless freeze-to-flush rate ratio
        * ζ = total excess air in same units as Cₑ
        * χ = atmospheric abundance of given gas
        * κ = ice fractionation coefficient of given gas

    ## Units
        **default units in** — `T`: °C, `T_m`: °C, `S`: ‰, `p`: atm, `zeta`: mol/kg, `omega`: dimensionless
        **default units out** — mol_gas/kg

    Args:
        gas (str): Gas whose concentration should be calculated
        T (float | PAGOSQuantity): Inflow temperature of the water
        T_m (float | PAGOSQuantity): In-situ temperature of the water
        S (float | PAGOSQuantity): Salinity of the water
        p (float | PAGOSQuantity): Pressure over the water
        zeta (float | PAGOSQuantity): Total excess air
        omega (float | PAGOSQuantity): Dimensionless freeze-to-flush rate ratio
    """
    kappa = get_ice_frac_coeff(gas)
    chi = abn(gas)
    ceq = calc_Ceq(gas, T, S, p)
    ceq_Tm = calc_Ceq(gas, T_m, S, p)
    dceq_dT = calc_dCeq_dT(gas, T_m, S, p)
    Lambda = 1 / (1 + omega * (kappa - 1) + dceq_dT / ceq_Tm * (T_m - T))
    return Lambda * (ceq + zeta * chi)


qs_dwarf_model = TracerModel(qs_dwarf)
