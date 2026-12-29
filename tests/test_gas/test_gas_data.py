from dataclasses import FrozenInstanceError

import pytest

from pagos import GASES, pQ
from pagos.constants import gases_info


def test_gas():
    Ar = GASES["Ar"]
    assert Ar.name == "Ar"
    assert Ar.molar_mass == pQ(39.948, "g_Ar/mol_Ar")
    assert Ar.abundance == pQ(0.934e-2, "mol_Ar/mol")
    assert [method.form for method in Ar.schmidt] == ["eyring", "cubic_T"]
    assert Ar.schmidt[0].coeffs == {"A": 0.02227, "Ea": 16.68}
    assert Ar.schmidt[0].note == (
        "interpolated from He, Ne, Kr and Xe (D against 1/√molar mass), "
        "as in R. Hamme's gas_diffusion.m"
    )
    assert Ar.schmidt[1].note is None
    assert Ar.ice_fractionation[0].value == pQ(0.49, "dimensionless")
    assert Ar.ice_fractionation[0].source == "Loose et al. 2023"
    assert Ar.sources == {
        "solubility": ["Jenkins et al. 2019", "Hamme & Emerson 2004"],
        "schmidt": ["Jähne et al. 1987", "Wanninkhof 1992"],
        "ice_fractionation": ["Loose et al. 2023"],
    }


def test_all_gases_are_read():
    # (test_add_gas.py may have added others after them)
    assert list(GASES)[: len(gases_info)] == list(gases_info)
    for name in gases_info:
        gas = GASES[name]
        assert gas.name == name
        for prop in ("solubility", "schmidt"):
            assert [
                (method.form, method.coeffs, method.source)
                for method in getattr(gas, prop)
            ] == [(m["form"], m["coeffs"], m["source"]) for m in gases_info[name][prop]]


def test_ice_fractionation_zero_is_not_missing():
    assert GASES["SF6"].ice_fractionation[0].value == pQ(0, "dimensionless")
    assert GASES["CO2"].ice_fractionation == ()
    assert "ice_fractionation" not in GASES["CO2"].sources


def test_read_only():
    Ar = GASES["Ar"]
    with pytest.raises(FrozenInstanceError):
        Ar.name = "He"
    with pytest.raises(FrozenInstanceError):
        Ar.schmidt[0].source = "me"
    with pytest.raises(FrozenInstanceError):
        Ar.ice_fractionation[0].value = 1
    with pytest.raises(TypeError):
        Ar.schmidt[0].coeffs["A"] = 1
