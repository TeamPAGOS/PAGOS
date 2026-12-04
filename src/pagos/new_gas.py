from __future__ import annotations

import ast

import numpy as np

from pagos.new_constants import (
    ABUNDANCES,
    CFC_WARNERWEISS_85_COEFFS,
    EYRING_36_COEFFS,
    EYRING_36_HAMME_SALT_CORRECTION,
    K100,
    MGC,
    MOLAR_MASSES,
    MOLAR_VOLUMES,
    NG_JENKINS_19_COEFFS,
    PAT,
    SF6_BULLISTER_02_COEFFS,
    WANNINKHOF_92_COEFFS,
    WANNINKHOF_92_SALTFACTOR_COEFFS,
    ArNeN2_HAMMEEMERSON_04_COEFFS,
)
from pagos.new_units import PAGOSQuantity, pQ
from pagos.new_core import unit_aware, unit_lookup
from pagos.new_water import new_calc_kinvisc, new_calc_vappres

PREDEFINED_GASES = ["He", "Ne", "Ar", "Kr", "Xe", "N2", "CFC11", "CFC12", "SF6"]

# Gases grouped according to properties
STABLETRANSIENTGASES = ["CFC11", "CFC12", "SF6"]
NOBLEGASES = ["He", "Ne", "Ar", "Kr", "Xe"]
BIOLOGICALGASES = ["N2"]


@unit_lookup("mol_g/mol")
def abn(gas: str):
    return ABUNDANCES[gas]


@unit_lookup("g_g/mol_g")
def molmass(gas: str):
    return MOLAR_MASSES[gas]


@unit_lookup("ccSTP_g/mol_g")
def molvol(gas: str):
    return MOLAR_VOLUMES[gas]


# Accessors for the coefficient tables. The rewritten functions below must read
# coefficients through these, not from the tables directly.
@unit_lookup(
    ["", "", "", "", "permille^-1", "permille^-1", "permille^-1", "permille^-2"],
)
def get_J19_coeffs(gas: str):
    return [
        NG_JENKINS_19_COEFFS[gas][c]
        for c in ["A0", "AR", "AL", "A1", "B0", "B1", "B2", "C0"]
    ]


@unit_lookup(["", "K^-1", "K^-2", "K^-3"])
def get_W92_coeffs(gas: str):
    return [WANNINKHOF_92_COEFFS[gas][c] for c in ["A", "B", "C", "D"]]


@unit_lookup(["", "K^-1", "K^-2", "K^-3"])
def get_W92_saltfactor_coeffs():
    return [WANNINKHOF_92_SALTFACTOR_COEFFS[c] for c in ["f0", "f1", "f2", "f3"]]


@unit_lookup(["cm^2/s", "kJ/mol"])
def get_E36_coeffs(gas: str):
    return [EYRING_36_COEFFS[gas][c] for c in ["A", "Ea"]]


@unit_lookup(
    ["", "", "", "", "permille^-1", "permille^-1", "permille^-1"],
)
def get_WW85_coeffs(gas: str):
    return list(CFC_WARNERWEISS_85_COEFFS[gas].values())


@unit_lookup(
    ["", "", "", "permille^-1", "permille^-1", "permille^-1"],
)
def get_B02_coeffs(gas: str):
    return list(SF6_BULLISTER_02_COEFFS[gas].values())


@unit_lookup(
    ["", "", "", "", "permille^-1", "permille^-1", "permille^-1"],
)
def get_HE04_coeffs(gas: str):
    return list(ArNeN2_HAMMEEMERSON_04_COEFFS[gas].values())


get_J19_coeffs("He")


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def __calc_Sc_W92(
    gas,
    T: float,
    S: float,
) -> float:
    # Wanninkhof 1992 method
    # salt factor for if the water is salty or not. Threshold is low, therefore this method is only recommended
    # for waters with salinity approx. equal to 34 g/kg.
    if S > 0.005:  # (> 5 permille)
        f0, f1, f2, f3 = get_W92_saltfactor_coeffs()
        saltfactor = (f0 + f1 * T + f2 * T**2 + f3 * T**3) / 0.94
    elif 0 <= S <= 0.005:
        saltfactor = 1
    else:
        raise ValueError("S must be a number >= 0.")
    A, B, C, D = get_W92_coeffs(gas)
    Sc = saltfactor * (A - B * T + C * T**2 - D * T**3)
    return Sc


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def __calc_Sc_HE17(gas, T: float, S: float) -> float:
    # Hamme & Emerson 2017 method
    # Eyring diffusivity calculation
    # units (cm2/s, kJ/mol)
    (A_coeff, activation_energy) = get_E36_coeffs(gas)
    D0 = A_coeff * np.exp(-activation_energy / (MGC * T.to("K")))  # -> cm2/s
    # Saltwater correction used by R. Hamme in her Matlab script (https://oceangaseslab.uvic.ca/download.html)
    D = D0 * (1 - 0.049 * S / EYRING_36_HAMME_SALT_CORRECTION)  # PSS78 as Salinity
    # Kinematic viscosity calculation
    nu_sw = new_calc_kinvisc(T, S)
    Sc = nu_sw / D
    return Sc


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def calc_Sc(gas: str, T: float, S: float) -> float:
    match gas:
        case "He" | "Ne" | "Ar" | "Kr" | "Xe" | "N2":
            return __calc_Sc_HE17(gas, T, S)
        case "CFC11" | "CFC12" | "SF6":
            return __calc_Sc_W92(gas, T, S)
    raise NotImplementedError(f"Sc calculation not implemented for {gas}")


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "mol_g/kg")
def __calc_Cstar_J19(gas, T: float, S: float) -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    A0, AR, AL, A1, B0, B1, B2, C0 = get_J19_coeffs(gas)
    Cstar = np.exp(
        A0
        + AR / T_N
        + AL * np.log(T_N)
        + A1 * T_N
        + S * (B0 + B1 * T_N + B2 * T_N**2)
        + S**2 * C0
    ) * pQ(1, f"mol_{gas}/kg")
    return Cstar


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_WW85(gas, T: float, S: float, ab: str = "default") -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    a1, a2, a3, a4, b1, b2, b3 = get_WW85_coeffs(gas)  # needs S in parts per thousand
    # TODO adopt for absolute salinity??
    # abundance
    if ab == "default":
        ab = ABUNDANCES[gas]
    # C* = F * abundance, concentration calculated from Warner and Weiss 1985
    # (F in mol/kg (per atm), abundance as mole fraction in mol_g/mol)
    Cstar = (
        np.exp(
            a1
            + a2 / T_N
            + a3 * np.log(T_N)
            + a4 * T_N**2
            + S * (b1 + b2 * T_N + b3 * T_N**2)
        )
        * pQ(1, "mol/kg")
        * ab
    )
    return Cstar


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_B02(gas, T: float, S: float, ab: str = "default") -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    a1, a2, a3, b1, b2, b3 = get_B02_coeffs(gas)  # don't know salinity unit
    # abundance
    if ab == "default":
        ab = ABUNDANCES[gas]
    # C* = F*abundance, concentration calculated from Bullister et al. 2002
    # (F in mol/kg (per atm), abundance as mole fraction in mol_g/mol)
    Cstar = (
        np.exp(a1 + a2 / T_N + a3 * np.log(T_N) + S * (b1 + b2 * T_N + b3 * T_N**2))
        * pQ(1, "mol/kg")
        * ab
    )
    return Cstar


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "mol_g/kg")
def __calc_Cstar_HE04(gas, T: float, S: float) -> float:
    T_K = T.to("K")
    A0, A1, A2, A3, B0, B1, B2 = get_HE04_coeffs(gas)  # PSS salinity
    # T_s, temperature expression used in the calculation of C*
    T_s = np.log((pQ(298.15, "degC") - T) / T_K)
    # C*, concentration calculated from Hamme and Emerson 2004. Multiplication by 10^-6 to have units of mol/kg
    Cstar = (
        np.exp(
            A0
            + A1 * T_s
            + A2 * T_s**2
            + A3 * T_s**3
            + S * (B0 + B1 * T_s + B2 * T_s**2)
        )
    ) * pQ(1e-6, f"mol_{gas}/kg")
    return Cstar


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def calc_Cstar(gas: str, T: float, S: float, ab: float | str = "default"):
    match gas:
        case "He" | "Ne" | "Ar" | "Kr" | "Xe":
            return __calc_Cstar_J19(gas, T, S)
        case "CFC11" | "CFC12":
            return __calc_Cstar_WW85(gas, T, S, ab)
        case "SF6":
            return __calc_Cstar_B02(gas, T, S, ab)
        case "N2":
            return __calc_Cstar_HE04(gas, T, S)
    raise NotImplementedError(f"C* calculation not implemented for {gas}")


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "ab": "mol_g/mol"},
    "mol_g/kg",
)
def calc_Ceq(gas, T: float, S: float, p: float, ab: float | str = "default") -> float:
    # vapour pressure over the water, calculated according to Dyck and Peschke 1995 (atm)
    e_w = new_calc_vappres(T).to("atm")
    # calculation of C*, the gas solubility/water-side concentration expressed in mol/kg
    Cstar = calc_Cstar(gas, T, S, ab)
    pref = (p - e_w) / (PAT - e_w)

    return pref * Cstar


if __name__ == "__main__":
    from pagos.visast_util import graph

    # the He version of the function is only rewritten on the first call with "He"
    print(__calc_Cstar_J19("He", 1, 2))

    he_version = __calc_Cstar_J19.fast.specialised["He"]
    graph(he_version.ast)
    print(ast.unparse(he_version.ast))
