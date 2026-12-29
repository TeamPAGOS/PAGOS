"""The structure of gases.json: every method uses a form that exists in gas.py, with
exactly the coefficients of that form, and has a source."""

import json
from pathlib import Path

import pytest

from pagos import gas

GASES_JSON = Path(gas.__file__).parent / "assets" / "gas" / "gases.json"
GASES = json.loads(GASES_JSON.read_text(encoding="utf-8"))["gases"]

# {property: {form: its coefficients and their units}}
COEFFS = {
    "solubility": {
        "vantHoffLin_SQuad": gas.VANTHOFFLIN_SQUAD_UNITS,
        "vantHoffQuad_SLin": gas.VANTHOFFQUAD_SLIN_UNITS,
        "scaledCubic_SLin": gas.SCALEDCUBIC_SLIN_UNITS,
    },
    "schmidt": {
        "eyring": gas.EYRING_UNITS,
        "cubic_T": gas.CUBIC_T_UNITS,
    },
}


def test_every_form_is_checked():
    # a form added to gas.py must be added to COEFFS above
    assert set(COEFFS["solubility"]) == set(gas.SOLUBILITY_FORMS)
    assert set(COEFFS["schmidt"]) == set(gas.SCHMIDT_FORMS)


@pytest.mark.parametrize("prop", COEFFS)
@pytest.mark.parametrize("name", GASES)
def test_methods(name, prop):
    assert GASES[name]["name"] == name
    for method in GASES[name].get(prop, []):
        assert method["form"] in COEFFS[prop]
        assert set(method["coeffs"]) == set(COEFFS[prop][method["form"]])
        assert all(isinstance(c, (int, float)) for c in method["coeffs"].values())
        assert method["source"]


@pytest.mark.parametrize("name", GASES)
def test_ice_fractionation(name):
    # not every gas has one
    if "ice_fractionation" in GASES[name]:
        entry = GASES[name]["ice_fractionation"]
        assert isinstance(entry["value"], (int, float))
        assert entry["source"]


@pytest.mark.parametrize("name", ["CO2", "Rn"])
def test_no_ice_fractionation(name):
    with pytest.raises(NotImplementedError, match=f"coefficient for {name}"):
        gas.get_ice_frac_coeff(name)
