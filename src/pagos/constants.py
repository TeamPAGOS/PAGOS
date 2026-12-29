from dataclasses import dataclass
import json
from pathlib import Path

from pagos.units import pQ

# gases json file
with open(
    Path(__file__).parent / "assets" / "gas" / "gases.json", "r", encoding="utf-8"
) as gases_file:
    gases_info = json.load(gases_file)["gases"]
# Atmospheric pressure
PAT = pQ(101325, "Pa")
# Molar gas constant
MGC = pQ(8.31446, "J/mol/K")
# Specific heat of water at 0 °C
# https://www.engineeringtoolbox.com/specific-heat-capacity-water-d_660.html
CPW = pQ(4219.9, "J/kg/K")
# Latent heat of fusion of water (J/kg)
LFW = pQ(333.55e3, "J/kg")
# Triple point of water
TPW = pQ(273.15, "K")

# constants for water.py calculations
GILL_82_COEFFS = {
    "a0": pQ(999.842594, "kg/m^3"),
    "a1": pQ(0.06793952, "kg/m^3/K"),
    "a2": pQ(-0.00909529, "kg/m^3/K^2"),
    "a3": pQ(0.0001001685, "kg/m^3/K^3"),
    "a4": pQ(-0.000001120083, "kg/m^3/K^4"),
    "a5": pQ(0.000000006536332, "kg/m^3/K^5"),
    "b0": pQ(0.824493, "kg/m^3/permille"),
    "b1": pQ(-0.0040899, "kg/m^3/permille/K"),
    "b2": pQ(0.000076438, "kg/m^3/permille/K^2"),
    "b3": pQ(-0.00000082467, "kg/m^3/permille/K^3"),
    "b4": pQ(0.0000000053875, "kg/m^3/permille/K^4"),
    "c0": pQ(-0.00572466, "kg/m^3/permille^(3/2)"),
    "c1": pQ(0.00010227, "kg/m^3/permille^(3/2)/K"),
    "c2": pQ(-0.0000016546, "kg/m^3/permille^(3/2)/K^2"),
    "d0": pQ(0.00048314, "kg/m^3/permille^2"),
}

DYCK_PESCHKE_95_COEFFS = {"p0": pQ(6.1078, "mbar"), "c": pQ(239.7, "delta_degC")}

SHARQAWY_10_COEFFS = {
    "m0": pQ(4.2844e-5, "kg/m/s"),
    "m1": pQ(1, "kg/m/s"),
    "m2": pQ(0.157, "delta_degC^-2"),
    "m3": pQ(64.993, "delta_degC"),
    "a1": pQ(0.01998, "delta_degC^-1"),
    "a2": pQ(9.52e-5, "delta_degC^-2"),
    "b1": pQ(0.07561, "delta_degC^-1"),
    "b2": pQ(4.724e-4, "delta_degC^-2"),
}


# constants for gas.py calculations. The solubility and Schmidt number coefficients of
# the gases are in gases.json.
ABUNDANCES = {
    gases_info[k]["name"]: pQ(
        gases_info[k]["abn [mol_g/mol]"], f"mol_{gases_info[k]['name']}/mol"
    )
    for k in gases_info
}

# molar volumes in units of cm3/mol, referenced to 0 degC and 1 atm = 1013.25 mbar, except
# CFC11, which is referenced to its boiling point of 297 K
# Sources: noble gases, Benson & Krause 1976; stable transient gases, NIST
# NOTE: cannot find them in Benson and Krause
# TODO more digits for CFCs
MOLAR_VOLUMES = {
    gases_info[k]["name"]: pQ(
        gases_info[k]["vmol [ccSTP_g/mol_g]"],
        f"ccSTP_{gases_info[k]['name']}/mol_{gases_info[k]['name']}",
    )
    for k in gases_info
}

# molar masses of the gases (g/mol)
MOLAR_MASSES = {
    gases_info[k]["name"]: pQ(
        gases_info[k]["mmol [g_g/mol_g]"],
        f"g_{gases_info[k]['name']}/mol_{gases_info[k]['name']}",
    )
    for k in gases_info
}

# useful normalising constant for solubility constans
K100 = pQ(100, "K")

# coefficients from Wanninkhof 1992 for the effect of salt on the Schmidt number
WANNINKHOF_92_SALTFACTOR_COEFFS = {
    "f0": pQ(1.052, "dimensionless"),
    "f1": pQ(1.3e-3, "K^-1"),
    "f2": pQ(5e-6, "K^-2"),
    "f3": pQ(-5e-7, "K^-3"),
}

# salinity in the salt correction of the Eyring diffusivity (see gas.py)
EYRING_36_HAMME_SALT_CORRECTION = pQ(35.5, "permille")

# coefficients from Weiss and Kyser 1978 solubility formula for Kr
Kr_WEISSKYSER_78_COEFFS = {
    "Kr": {
        "A1": -57.2596,
        "A2": 87.4242,
        "A3": 22.9332,
        "B1": -0.008723,
        "B2": -0.002793,
        "B3": 0.0012398,
    }
}

# ice fractionation coefficients for dissolved gases undergoing freezing from seawater to
# sea ice. NGs are from Loose et al. 2023. For salt, 0.3 was assumed according to
# Loose 2016. Others assumed to be 0 for now.
# TODO update these after review of the literature
ICE_FRACTIONATION_COEFFS = {
    "He": 1.33,
    "Ne": 0.83,
    "Ar": 0.49,
    "Kr": 0.4,
    "Xe": 0.5,
    "SF6": 0,
    "CFC11": 0,
    "CFC12": 0,
    "S": 0.3,
}
