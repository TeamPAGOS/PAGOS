from __future__ import annotations

import ast
import inspect
import math
import re
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, replace
from numbers import Real
from types import MappingProxyType
from typing import Callable

import numpy as np

from pagos.constants import (
    EYRING_36_HAMME_SALT_CORRECTION,
    ICE_FRACTIONATION_SALT,
    K100,
    MGC,
    PAT,
    WANNINKHOF_92_SALTFACTOR_COEFFS,
)
from pagos.core import forget_versions_per_gas, unit_aware, unit_lookup
from pagos.exceptions import UnknownGasError
from pagos.gas_data import GASES, CalcMethod, Constant, Gas
from pagos.units import PAGOSQuantity, define_gas_units, pQ, ureg
from pagos.water import calc_kinvisc, calc_vappres, calc_vappres_Tderiv


@unit_lookup("mol_g/mol")
def abn(gas: str):
    return GASES[gas].abundance


@unit_lookup("g_g/mol_g")
def molmass(gas: str):
    return GASES[gas].molar_mass


@unit_lookup("ccSTP_g/mol_g")
def molvol(gas: str):
    return GASES[gas].molar_volume


# Accessors for the coefficient tables. The rewritten functions below must read
# coefficients through these, not from the tables directly.
@unit_lookup(["", "K^-1", "K^-2", "K^-3"])
def get_W92_saltfactor_coeffs():
    return [WANNINKHOF_92_SALTFACTOR_COEFFS[c] for c in ["f0", "f1", "f2", "f3"]]


def find_coeffs(gas: str, prop: str, form: str) -> Mapping[str, float]:
    # coefficients of a gas for one form of a property ("solubility" or "schmidt"), as
    # plain numbers
    for method in getattr(GASES[gas], prop):
        if method.form == form:
            return method.coeffs
    raise NotImplementedError(f"No {form} {prop} coefficients for {gas}")


class FormByGas(dict):
    # {gas: what `forms` has for the form it uses}, for one property ("solubility" or
    # "schmidt"). A gas uses the first form listed for it in gases.json (or add_gas).
    def __init__(self, prop: str, forms: dict):
        self.prop = prop
        self.forms = forms
        for gas in GASES.values():
            self.add(gas)

    def add(self, gas: Gas):
        methods = getattr(gas, self.prop)
        if methods:
            self[gas.name] = self.forms[methods[0].form]

    # a clear error for a gas that is not in the dictionary
    def __missing__(self, gas):
        if gas not in GASES:
            raise UnknownGasError(gas, GASES)
        raise NotImplementedError(f"No {self.prop} calculation implemented for {gas}")


# coefficients of the eyring form, with their units (not in gases.json)
EYRING_UNITS = {"A": "cm^2/s", "Ea": "kJ/mol"}


@unit_lookup(list(EYRING_UNITS.values()))
def get_eyring_coeffs(gas: str):
    coeffs = find_coeffs(gas, "schmidt", "eyring")
    return [pQ(coeffs[c], units) for c, units in EYRING_UNITS.items()]


# coefficients of the cubic_T form, with their units (not in gases.json)
CUBIC_T_UNITS = {"A": "", "B": "K^-1", "C": "K^-2", "D": "K^-3"}


@unit_lookup(list(CUBIC_T_UNITS.values()))
def get_cubic_T_coeffs(gas: str):
    coeffs = find_coeffs(gas, "schmidt", "cubic_T")
    return [pQ(coeffs[c], units) for c, units in CUBIC_T_UNITS.items()]


# coefficients of the vantHoffLin_SQuad form, with their units (not in gases.json)
VANTHOFFLIN_SQUAD_UNITS = {
    "A0": "",
    "AR": "",
    "AL": "",
    "A1": "",
    "B0": "permille^-1",
    "B1": "permille^-1",
    "B2": "permille^-1",
    "C0": "permille^-2",
}


@unit_lookup(list(VANTHOFFLIN_SQUAD_UNITS.values()))
def get_vantHoffLin_SQuad_coeffs(gas: str):
    coeffs = find_coeffs(gas, "solubility", "vantHoffLin_SQuad")
    return [pQ(coeffs[c], units) for c, units in VANTHOFFLIN_SQUAD_UNITS.items()]


# coefficients of the vantHoffQuad_SLin form, with their units (not in gases.json)
VANTHOFFQUAD_SLIN_UNITS = {
    "a1": "",
    "a2": "",
    "a3": "",
    "a4": "",
    "b1": "permille^-1",
    "b2": "permille^-1",
    "b3": "permille^-1",
}


@unit_lookup(list(VANTHOFFQUAD_SLIN_UNITS.values()))
def get_vantHoffQuad_SLin_coeffs(gas: str):
    coeffs = find_coeffs(gas, "solubility", "vantHoffQuad_SLin")
    return [pQ(coeffs[c], units) for c, units in VANTHOFFQUAD_SLIN_UNITS.items()]


# coefficients of the scaledCubic_SLin form, with their units (not in gases.json)
SCALEDCUBIC_SLIN_UNITS = {
    "A0": "",
    "A1": "",
    "A2": "",
    "A3": "",
    "B0": "permille^-1",
    "B1": "permille^-1",
    "B2": "permille^-1",
}


@unit_lookup(list(SCALEDCUBIC_SLIN_UNITS.values()))
def get_scaledCubic_SLin_coeffs(gas: str):
    coeffs = find_coeffs(gas, "solubility", "scaledCubic_SLin")
    return [pQ(coeffs[c], units) for c, units in SCALEDCUBIC_SLIN_UNITS.items()]


def warn_if_ab_given(ab, function_name: str):
    # for the solubility forms that do not use the abundance
    if not isinstance(ab, str):
        warnings.warn(f"ab argument is not implemented for {function_name}, ignoring")


@unit_lookup("dimensionless")
def get_ice_frac_coeff(gas: str):
    # fractionation undergone by dissolved gases when seawater freezes to sea ice
    # TODO update the values in gases.json after review of the literature
    if gas == "S":  # salt
        return ICE_FRACTIONATION_SALT
    if not GASES[gas].ice_fractionation:
        raise NotImplementedError(f"No ice fractionation coefficient for {gas}")
    return GASES[gas].ice_fractionation[0].value


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def __calc_Sc_cubic_T(
    gas,
    T: float,
    S: float,
) -> float:
    # Wanninkhof 1992 method. The coefficients are for Sc in freshwater
    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    # salt factor for if the water is salty or not. Threshold is low, therefore this method is only recommended
    # for waters with salinity approx. equal to 34 g/kg.
    if S > 0.005:  # (> 5 permille)
        f0, f1, f2, f3 = get_W92_saltfactor_coeffs()
        saltfactor = (f0 + f1 * T + f2 * T**2 + f3 * T**3) / 0.94
    elif 0 <= S <= 0.005:
        saltfactor = 1
    else:
        raise ValueError("S must be a number >= 0.")
    A, B, C, D = get_cubic_T_coeffs(gas)
    Sc = saltfactor * (A - B * T + C * T**2 - D * T**3)
    return Sc


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def __calc_Sc_eyring(gas, T: float, S: float) -> float:
    # Hamme & Emerson 2017 method
    # Eyring diffusivity calculation
    # units (cm2/s, kJ/mol)
    (A_coeff, activation_energy) = get_eyring_coeffs(gas)
    D0 = A_coeff * np.exp(-activation_energy / (MGC * T.to("K")))  # -> cm2/s
    # Saltwater correction used by R. Hamme in her Matlab script (https://oceangaseslab.uvic.ca/download.html)
    D = D0 * (1 - 0.049 * S / EYRING_36_HAMME_SALT_CORRECTION)  # PSS78 as Salinity
    # Kinematic viscosity calculation
    nu_sw = calc_kinvisc(T, S)
    Sc = nu_sw / D
    return Sc


# the Schmidt number forms, by the names used in gases.json
SCHMIDT_FORMS = {"eyring": __calc_Sc_eyring, "cubic_T": __calc_Sc_cubic_T}
SCHMIDT = FormByGas("schmidt", SCHMIDT_FORMS)


@unit_aware({"gas": None, "T": "degC", "S": "permille"}, "dimensionless")
def calc_Sc(gas: str, T: float, S: float) -> float:
    return SCHMIDT[gas](gas, T, S)


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_vantHoffLin_SQuad(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_Cstar_vantHoffLin_SQuad")
    T_K = T.to("K")
    T_N = T_K / K100
    A0, AR, AL, A1, B0, B1, B2, C0 = get_vantHoffLin_SQuad_coeffs(gas)
    # C*, concentration calculated from Jenkins et al. 2019
    Cstar = np.exp(
        A0
        + AR / T_N
        + AL * np.log(T_N)
        + A1 * T_N
        + S * (B0 + B1 * T_N + B2 * T_N**2)
        + S**2 * C0
    ) * pQ(1, f"mol_{gas}/kg")
    return Cstar


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/K"
)
def __calc_dCstar_dT_vantHoffLin_SQuad(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_dCstar_dT_vantHoffLin_SQuad")
    T_K = T.to("K")
    T_N = T_K / K100
    Cstar = __calc_Cstar_vantHoffLin_SQuad(gas, T, S)
    A0, AR, AL, A1, B0, B1, B2, C0 = get_vantHoffLin_SQuad_coeffs(gas)
    dexp_dTN = -AR / T_N**2 + AL / T_N + A1 + S * (B1 + 2 * B2 * T_N)
    return 1 / K100 * Cstar * dexp_dTN


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/permille"
)
def __calc_dCstar_dS_vantHoffLin_SQuad(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_dCstar_dS_vantHoffLin_SQuad")
    T_K = T.to("K")
    T_N = T_K / K100
    Cstar = __calc_Cstar_vantHoffLin_SQuad(gas, T, S)
    A0, AR, AL, A1, B0, B1, B2, C0 = get_vantHoffLin_SQuad_coeffs(gas)
    dexp_dS = B0 + B1 * T_N + B2 * T_N**2 + 2 * S * C0
    return Cstar * dexp_dS


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_vantHoffQuad_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    # needs S in parts per thousand
    a1, a2, a3, a4, b1, b2, b3 = get_vantHoffQuad_SLin_coeffs(gas)
    # TODO adopt for absolute salinity??
    # abundance
    if ab == "default":
        ab = GASES[gas].abundance
    # C* = F * abundance, with F as in Weiss and Price 1980 (CO2), Warner and Weiss 1985
    # (CFCs) and Bullister et al. 2002 (SF6, which has no a4 term: a4 = 0)
    # (F in mol/kg, at 1 atm of moist air: water vapour and fugacity corrections included;
    # abundance as mole fraction in mol_g/mol)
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


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/K"
)
def __calc_dCstar_dT_vantHoffQuad_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    Cstar = __calc_Cstar_vantHoffQuad_SLin(gas, T, S, ab)
    a1, a2, a3, a4, b1, b2, b3 = get_vantHoffQuad_SLin_coeffs(gas)
    dexp_dTN = -a2 / T_N**2 + a3 / T_N + 2 * a4 * T_N + S * (b2 + 2 * b3 * T_N)
    return 1 / K100 * Cstar * dexp_dTN


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"},
    "mol_g/kg/permille",
)
def __calc_dCstar_dS_vantHoffQuad_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    T_K = T.to("K")
    T_N = T_K / K100
    Cstar = __calc_Cstar_vantHoffQuad_SLin(gas, T, S, ab)
    a1, a2, a3, a4, b1, b2, b3 = get_vantHoffQuad_SLin_coeffs(gas)
    dexp_dS = b1 + b2 * T_N + b3 * T_N**2
    return Cstar * dexp_dS


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_scaledCubic_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_Cstar_scaledCubic_SLin")
    T_K = T.to("K")
    A0, A1, A2, A3, B0, B1, B2 = get_scaledCubic_SLin_coeffs(gas)  # PSS salinity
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


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/K"
)
def __calc_dCstar_dT_scaledCubic_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_dCstar_dT_scaledCubic_SLin")
    T_K = T.to("K")
    T_s = np.log((pQ(298.15, "degC") - T) / T_K)
    Cstar = __calc_Cstar_scaledCubic_SLin(gas, T, S)
    A0, A1, A2, A3, B0, B1, B2 = get_scaledCubic_SLin_coeffs(gas)
    # T_s = ln(298.15 - t) - ln(273.15 + t), with t in °C
    dTs_dT = -1 / (pQ(298.15, "degC") - T) - 1 / T_K
    dexp_dTs = A1 + 2 * A2 * T_s + 3 * A3 * T_s**2 + S * (B1 + 2 * B2 * T_s)
    return Cstar * dexp_dTs * dTs_dT


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/permille"
)
def __calc_dCstar_dS_scaledCubic_SLin(
    gas, T: float, S: float, ab: str = "default"
) -> float:
    warn_if_ab_given(ab, "__calc_dCstar_dS_scaledCubic_SLin")
    T_K = T.to("K")
    T_s = np.log((pQ(298.15, "degC") - T) / T_K)
    Cstar = __calc_Cstar_scaledCubic_SLin(gas, T, S)
    A0, A1, A2, A3, B0, B1, B2 = get_scaledCubic_SLin_coeffs(gas)
    dexp_dS = B0 + B1 * T_s + B2 * T_s**2
    return Cstar * dexp_dS


@dataclass(frozen=True)
class SolubilityForm:
    """The functions of one solubility equation: C* and its derivatives.

    For add_gas, they are @unit_aware functions of (gas, T, S). PAGOS calculates a
    derivative that is left out numerically.
    """

    Cstar: Callable
    dCstar_dT: Callable | None = None
    dCstar_dS: Callable | None = None


# the solubility forms, by the names used in gases.json
SOLUBILITY_FORMS = {
    "vantHoffLin_SQuad": SolubilityForm(
        __calc_Cstar_vantHoffLin_SQuad,
        __calc_dCstar_dT_vantHoffLin_SQuad,
        __calc_dCstar_dS_vantHoffLin_SQuad,
    ),
    "vantHoffQuad_SLin": SolubilityForm(
        __calc_Cstar_vantHoffQuad_SLin,
        __calc_dCstar_dT_vantHoffQuad_SLin,
        __calc_dCstar_dS_vantHoffQuad_SLin,
    ),
    "scaledCubic_SLin": SolubilityForm(
        __calc_Cstar_scaledCubic_SLin,
        __calc_dCstar_dT_scaledCubic_SLin,
        __calc_dCstar_dS_scaledCubic_SLin,
    ),
}
SOLUBILITY = FormByGas("solubility", SOLUBILITY_FORMS)


# {gas: SolubilityForm} for the gases whose solubility is calculated with the user's own
# functions of (gas, T, S), see add_gas
ADDED_SOLUBILITY = {}

# the steps in T and S for the numerical derivatives
STEP_T = pQ(0.01, "delta_degC")
STEP_S = pQ(0.01, "permille")


# (group_calls: both points get the same Monte Carlo factors, else the slope would be
# nonsense)
@unit_aware(
    {"gas": None, "T": "degC", "S": "permille"}, "mol_g/kg/K", group_calls=True
)
def numerical_dCstar_dT(gas, T: float, S: float) -> float:
    # slope between two points around T
    above = ADDED_SOLUBILITY[gas].Cstar(gas, T + STEP_T, S)
    below = ADDED_SOLUBILITY[gas].Cstar(gas, T - STEP_T, S)
    return (above - below) / (2 * STEP_T)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille"}, "mol_g/kg/permille", group_calls=True
)
def numerical_dCstar_dS(gas, T: float, S: float) -> float:
    # Slope at S of the parabola through three points. All are at S or above, as S - STEP_S
    # would be negative in fresh water.
    C0 = ADDED_SOLUBILITY[gas].Cstar(gas, T, S)
    C1 = ADDED_SOLUBILITY[gas].Cstar(gas, T, S + STEP_S)
    C2 = ADDED_SOLUBILITY[gas].Cstar(gas, T, S + 2 * STEP_S)
    return (4 * C1 - C2 - 3 * C0) / (2 * STEP_S)


def as_solubility_form(given: Callable | SolubilityForm) -> SolubilityForm:
    # what the user gave to add_gas, with numerical derivatives where there are none
    if not isinstance(given, SolubilityForm):
        given = SolubilityForm(given)
    return SolubilityForm(
        given.Cstar,
        given.dCstar_dT or numerical_dCstar_dT,
        given.dCstar_dS or numerical_dCstar_dS,
    )


# The user's functions have no ab, but PAGOS calls all solubility functions with it


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def __calc_Cstar_added(gas, T: float, S: float, ab: str = "default") -> float:
    warn_if_ab_given(ab, f"the solubility of {gas}")
    return ADDED_SOLUBILITY[gas].Cstar(gas, T, S)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/K"
)
def __calc_dCstar_dT_added(gas, T: float, S: float, ab: str = "default") -> float:
    warn_if_ab_given(ab, f"the solubility of {gas}")
    return ADDED_SOLUBILITY[gas].dCstar_dT(gas, T, S)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/permille"
)
def __calc_dCstar_dS_added(gas, T: float, S: float, ab: str = "default") -> float:
    warn_if_ab_given(ab, f"the solubility of {gas}")
    return ADDED_SOLUBILITY[gas].dCstar_dS(gas, T, S)


ADDED_FORM = SolubilityForm(
    __calc_Cstar_added, __calc_dCstar_dT_added, __calc_dCstar_dS_added
)


@unit_aware({"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg")
def calc_Cstar(gas: str, T: float, S: float, ab: float | str = "default"):
    return SOLUBILITY[gas].Cstar(gas, T, S, ab)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/K"
)
def calc_dCstar_dT(gas: str, T: float, S: float, ab: float | str = "default"):
    return SOLUBILITY[gas].dCstar_dT(gas, T, S, ab)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "ab": "mol_g/mol"}, "mol_g/kg/permille"
)
def calc_dCstar_dS(gas: str, T: float, S: float, ab: float | str = "default"):
    return SOLUBILITY[gas].dCstar_dS(gas, T, S, ab)


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "ab": "mol_g/mol"},
    "mol_g/kg",
)
def calc_Ceq(gas, T: float, S: float, p: float, ab: float | str = "default") -> float:
    # vapour pressure over the water, calculated according to Dyck and Peschke 1995 (atm)
    e_w = calc_vappres(T).to("atm")
    # calculation of C*, the gas solubility/water-side concentration expressed in mol/kg
    Cstar = calc_Cstar(gas, T, S, ab)
    pref = (p - e_w) / (PAT - e_w)

    return pref * Cstar


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "ab": "mol_g/mol"},
    "mol_g/kg/K",
)
def calc_dCeq_dT(
    gas, T: float, S: float, p: float, ab: float | str = "default"
) -> float:
    # vapour pressure over the water, calculated according to Dyck and Peschke 1995 (atm)
    e_w = calc_vappres(T).to("atm")
    de_w_dT = calc_vappres_Tderiv(T).to("atm/K")
    # calculation of C*, the gas solubility/water-side concentration expressed in mol/kg
    Cstar = calc_Cstar(gas, T, S, ab)
    dCstar_dT = calc_dCstar_dT(gas, T, S, ab)
    pref = (p - e_w) / (PAT - e_w)

    return pref * (dCstar_dT - Cstar * de_w_dT * (1 / (p - e_w) - 1 / (PAT - e_w)))


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "ab": "mol_g/mol"},
    "mol_g/kg/permille",
)
def calc_dCeq_dS(
    gas, T: float, S: float, p: float, ab: float | str = "default"
) -> float:
    # vapour pressure over the water, calculated according to Dyck and Peschke 1995 (atm)
    e_w = calc_vappres(T).to("atm")
    # calculation of C*, the gas solubility/water-side concentration expressed in mol/kg
    dCstar_dS = calc_dCstar_dS(gas, T, S, ab)
    pref = (p - e_w) / (PAT - e_w)

    return pref * dCstar_dS


@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "ab": "mol_g/mol"},
    "mol_g/kg/atm",
)
def calc_dCeq_dp(
    gas, T: float, S: float, p: float, ab: float | str = "default"
) -> float:
    # vapour pressure over the water, calculated according to Dyck and Peschke 1995 (atm)
    e_w = calc_vappres(T).to("atm")
    # calculation of C*, the gas solubility/water-side concentration expressed in mol/kg
    Cstar = calc_Cstar(gas, T, S, ab)
    return Cstar / (PAT - e_w)


# the coefficients of each form and their units, by property
COEFF_UNITS = {
    "solubility": {
        "vantHoffLin_SQuad": VANTHOFFLIN_SQUAD_UNITS,
        "vantHoffQuad_SLin": VANTHOFFQUAD_SLIN_UNITS,
        "scaledCubic_SLin": SCALEDCUBIC_SLIN_UNITS,
    },
    "schmidt": {
        "eyring": EYRING_UNITS,
        "cubic_T": CUBIC_T_UNITS,
    },
}


def is_number(x) -> bool:
    return isinstance(x, Real) and math.isfinite(x)


def is_function(method) -> bool:
    # whether a method given to add_gas is the user's own function, not a CalcMethod
    return inspect.isfunction(method) or isinstance(method, SolubilityForm)


def check_function_is_unit_aware(function: Callable, units: str):
    if getattr(function, "units_out", None) is None or not hasattr(function, "fast"):
        raise TypeError(
            f"PAGOS needs the units of {function!r}. Write this line above its `def`, "
            "with the units that it uses:\n"
            '    @unit_aware({"gas": None, "T": "degC", "S": "permille"}, '
            f'"{units}")'
        )


def describe_mc(function: Callable, gas: str) -> list:
    # the mc() calls of a function for this gas: relative error, share and group of each
    sites = function.fast.mc_sites_of(gas)
    groups = [sites.groups.get(name) for name in sites.errors]
    return [
        (error, share, group if group and group[0] == "user" else None)
        for error, share, group in zip(
            sites.errors.values(), sites.share.values(), groups
        )
    ]


def func_to_CalcMethod(function: Callable | SolubilityForm) -> CalcMethod:
    # how the user's function is listed in the Gas: with its name and docstring
    if isinstance(function, SolubilityForm):
        function = function.Cstar
    # (__wrapped__: the docstring without the units that @unit_aware adds)
    source = inspect.getdoc(function.__wrapped__) or None
    return CalcMethod(function.__name__, MappingProxyType({}), source)


def check_methods(prop: str, methods: list) -> tuple[CalcMethod, ...]:
    # The methods given to add_gas for a property ("solubility" or "schmidt"): raises an
    # error if PAGOS could not calculate with one of them, and returns read-only copies
    if not isinstance(methods, (list, tuple)):
        raise TypeError(f"{prop} must be a list of CalcMethods or functions")
    forms = COEFF_UNITS[prop]
    checked = []
    for method in methods:
        if is_function(method):
            functions = [(method, "dimensionless")]
            if prop == "solubility":
                form = as_solubility_form(method)
                functions = [
                    (form.Cstar, "mol_g/kg"),
                    (form.dCstar_dT, "mol_g/kg/K"),
                    (form.dCstar_dS, "mol_g/kg/permille"),
                ]
            for function, units in functions:
                check_function_is_unit_aware(function, units)
            checked.append(func_to_CalcMethod(method))
            continue
        if not isinstance(method, CalcMethod):
            raise TypeError(
                f"{prop} must be a list of CalcMethods or functions, not of {method!r}"
            )
        if method.form not in forms:
            raise ValueError(
                f"PAGOS has no {prop} form {method.form!r}, only {', '.join(forms)}"
            )
        names = list(forms[method.form])
        if set(method.coeffs) != set(names):
            raise ValueError(
                f"the {prop} form {method.form} needs the coefficients "
                f"{', '.join(names)}, not {', '.join(method.coeffs)}"
            )
        for name, value in method.coeffs.items():
            if not is_number(value):
                raise TypeError(
                    f"the coefficient {name} of {method.form} must be a plain number "
                    f"in '{forms[method.form][name]}', not {value!r}"
                )
        if not method.source:
            raise ValueError(f"the {prop} form {method.form} needs a source")
        checked.append(replace(method, coeffs=MappingProxyType(dict(method.coeffs))))
    return tuple(checked)


def check_constants(prop: str, constants: list[Constant]) -> tuple[Constant, ...]:
    # as check_methods, for a dimensionless property with single values
    if not isinstance(constants, (list, tuple)):
        raise TypeError(f"{prop} must be a list of Constants")
    checked = []
    for constant in constants:
        if not isinstance(constant, Constant):
            raise TypeError(f"{prop} must be a list of Constants, not of {constant!r}")
        if not constant.source:
            raise ValueError(f"the {prop} value {constant.value} needs a source")
        value = constant.value
        if is_number(value):
            value = pQ(value, "dimensionless")
        checked.append(replace(constant, value=value.to("dimensionless")))
    return tuple(checked)


def add_gas(
    name: str,
    molar_mass: float,
    abundance: float,
    molar_volume: float = 22414,
    solubility: list[CalcMethod | Callable | SolubilityForm] = (),
    schmidt: list[CalcMethod | Callable] = (),
    ice_fractionation: list[Constant] = (),
) -> Gas:
    """Adds a gas to PAGOS, for as long as Python runs. It can then be used like the
    gases of PAGOS: in units (e.g. mol_N2O), in the gas functions and in models.

    The solubility and the Schmidt number are calculated either with an equation that
    PAGOS has, given as a CalcMethod with its coefficients, or with your own @unit_aware
    function of (gas, T, S). The docstring of the function is stored as its source. The
    first method (or value) in each list is the one PAGOS uses. Without any, the
    functions that need them raise an error for this gas.

    Args:
        name (str): name of the gas, of letters and digits
        molar_mass (float): in g/mol
        abundance (float): in the atmosphere, in mol/mol
        molar_volume (float): in ccSTP/mol. The default is that of an ideal gas, 22414
            (1.5% too high for SF6, 0.7% for CO2). It is only used for ccSTP units and
            molvol.
        solubility (list): methods for calculating C*, the concentration in equilibrium
            with 1 atm of moist air: CalcMethods, functions that return mol_g/kg, or
            SolubilityForms, for functions with analytic derivatives. Without these,
            PAGOS calculates the derivatives of your function numerically.
        schmidt (list): methods for calculating the Schmidt number: CalcMethods or
            functions that return a dimensionless number
        ice_fractionation (list[Constant]): partitioning coefficients between ice and
            water

    Returns:
        Gas: the new gas, also available as GASES[name]
    """
    # Check everything before changing anything, so that a mistake leaves no half-added
    # gas behind. ("g" and "gas" are generic units, e.g. mol_g, and "S" is salt.)
    if not re.fullmatch("[A-Za-z0-9]+", name) or name in ("g", "gas", "S"):
        raise ValueError(
            f"{name!r} cannot be the name of a gas: use letters and digits only, and "
            "not g, gas or S"
        )
    for argument, value, units in (
        ("molar_mass", molar_mass, "g/mol"),
        ("molar_volume", molar_volume, "ccSTP/mol"),
        ("abundance", abundance, "mol/mol"),
    ):
        if not is_number(value) or value <= 0:
            raise ValueError(
                f"{argument} must be a positive number in {units}, not {value!r}"
            )
    solubility_methods = check_methods("solubility", solubility)
    schmidt_methods = check_methods("schmidt", schmidt)
    ice_fractionation = check_constants("ice_fractionation", ice_fractionation)

    is_new = name not in GASES
    if is_new:
        define_gas_units(ureg, name, molar_mass, molar_volume)

    gas = Gas(
        name=name,
        molar_mass=pQ(molar_mass, f"g_{name}/mol_{name}"),
        molar_volume=pQ(molar_volume, f"ccSTP_{name}/mol_{name}"),
        abundance=pQ(abundance, f"mol_{name}/mol"),
        solubility=solubility_methods,
        schmidt=schmidt_methods,
        ice_fractionation=ice_fractionation,
    )
    # The user's functions, if PAGOS will use them (first in the list), with the PAGOS
    # function that calls each
    functions = {}
    own_solubility = own_schmidt = None
    if solubility and is_function(solubility[0]):
        own_solubility = as_solubility_form(solubility[0])
        functions[calc_Cstar] = own_solubility.Cstar
        functions[calc_dCstar_dT] = own_solubility.dCstar_dT
        functions[calc_dCstar_dS] = own_solubility.dCstar_dS
    if schmidt and is_function(schmidt[0]):
        own_schmidt = schmidt[0]
        functions[calc_Sc] = own_schmidt
    T, S = pQ(10, "degC"), pQ(35, "permille")  # for trying the functions

    if not is_new:
        # PAGOS caches the data of a gas the first time they are used, so they cannot be
        # changed. Adding the same gas again (e.g. re-running a notebook cell) is fine.
        # A function is the same if it gives the same result, and has the same mc().
        if gas != GASES[name] or not all(
            np.isclose(function(name, T, S), calc(name, T, S), rtol=1e-9, atol=0)
            and describe_mc(function, name) == describe_mc(calc, name)
            for calc, function in functions.items()
        ):
            raise ValueError(
                f"PAGOS already has a gas {name!r} with other data. Use another name, "
                "or restart Python if you added it yourself and want to change it."
            )
        return GASES[name]

    # Try the functions before adding the gas, so that a mistake can still be corrected.
    # (The numerical derivatives only work once the gas is added.)
    for calc, function in functions.items():
        if function not in (numerical_dCstar_dT, numerical_dCstar_dS):
            function(name, T, S).to(calc.units_out)

    GASES[name] = gas
    if own_solubility:
        ADDED_SOLUBILITY[name] = own_solubility
        SOLUBILITY[name] = ADDED_FORM
    else:
        SOLUBILITY.add(gas)
    if own_schmidt:
        SCHMIDT[name] = own_schmidt
    else:
        SCHMIDT.add(gas)
    forget_versions_per_gas()
    return gas
