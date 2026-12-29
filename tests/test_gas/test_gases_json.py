"""The solubility and Schmidt number entries of gases.json against the tables in
constants.py. Only needed while the coefficients are in both places."""

import json
from pathlib import Path

import pagos
from pagos import constants

GASES_JSON = Path(pagos.__file__).parent / "assets" / "gas" / "gases.json"
GASES = json.loads(GASES_JSON.read_text(encoding="utf-8"))["gases"]

# (form, table in constants.py) of every method in gases.json
TABLES = [
    ("vantHoffLin_SQuad", constants.NG_JENKINS_19_COEFFS),
    ("vantHoffQuad_SLin", constants.CFC_WARNERWEISS_85_COEFFS),
    ("vantHoffQuad_SLin", constants.CO2_WEISSPRICE_80_COEFFS),
    ("vantHoffQuad_SLin", constants.SF6_BULLISTER_02_COEFFS),
    ("scaledCubic_SLin", constants.ArNeN2_HAMMEEMERSON_04_COEFFS),
]


def test_solubility_coeffs_match_constants():
    expected = {}
    for form, table in TABLES:
        for gas, coeffs in table.items():
            numbers = {k: getattr(c, "magnitude", c) for k, c in coeffs.items()}
            # Bullister et al. 2002 (SF6) has no a4 term
            if gas == "SF6":
                numbers["a4"] = 0
            expected[gas, form] = numbers

    found = {
        (gas, method["form"]): method["coeffs"]
        for gas, info in GASES.items()
        for method in info["solubility"]
    }
    assert found == expected


def test_default_solubility_forms():
    # the first method is the default: the one calc_Cstar uses now
    defaults = {gas: info["solubility"][0]["form"] for gas, info in GASES.items()}
    assert defaults == (
        dict.fromkeys(["He", "Ne", "Ar", "Kr", "Xe"], "vantHoffLin_SQuad")
        | dict.fromkeys(["CFC11", "CFC12", "CO2", "SF6"], "vantHoffQuad_SLin")
        | {"N2": "scaledCubic_SLin"}
    )


def test_schmidt_coeffs_match_constants():
    expected = {
        (gas, form): {k: c.magnitude for k, c in coeffs.items()}
        for form, table in [
            ("eyring", constants.EYRING_36_COEFFS),
            ("cubic_T", constants.WANNINKHOF_92_COEFFS),
        ]
        for gas, coeffs in table.items()
    }
    found = {
        (gas, method["form"]): method["coeffs"]
        for gas, info in GASES.items()
        for method in info["schmidt"]
    }
    assert found == expected


def test_default_schmidt_forms():
    # the first method is the default: the one calc_Sc uses now
    defaults = {gas: info["schmidt"][0]["form"] for gas, info in GASES.items()}
    assert defaults == (
        dict.fromkeys(["He", "Ne", "Ar", "Kr", "Xe", "N2"], "eyring")
        | dict.fromkeys(["CFC11", "CFC12", "CO2", "SF6"], "cubic_T")
    )
