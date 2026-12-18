from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import qs_dwarf_model
from pagos.units import pQ

HE = pQ(1.6151821219312346e-09, "mol_He/kg")
NE = pQ(8.126680021226559e-09, "mol_Ne/kg")


def test_run_qs_dwarf_with_floats():
    inputs = dict(T=1, T_m=-1, S=34, p=0.96, zeta=1e-5, omega=0.3)
    qsdwarfHe = qs_dwarf_model.run("He", **inputs)
    qsdwarfNe = qs_dwarf_model.run("Ne", **inputs)

    assert_allclose(qsdwarfHe, HE)
    assert_allclose(qsdwarfNe, NE)


def test_run_qs_dwarf_with_quantities():
    quantities = dict(
        T=pQ(1, "degC"),
        T_m=pQ(-1, "degC"),
        S=pQ(34, "permille"),
        p=pQ(0.96, "atm"),
        zeta=pQ(1e-5, "mol/kg"),
        omega=pQ(0.3, "dimensionless"),
    )
    qsdwarfHe = qs_dwarf_model.run("He", **quantities)
    qsdwarfNe = qs_dwarf_model.run("Ne", **quantities)

    assert_allclose(qsdwarfHe, HE)
    assert_allclose(qsdwarfNe, NE)


def test_run_qs_dwarf_with_mixed_inputs():
    qsdwarfHe = qs_dwarf_model.run(
        "He",
        T=1,
        T_m=pQ(272.15, "K"),
        S=34,
        p=pQ(0.96, "atm"),
        zeta=1e-5,
        omega=0.3,
    )
    qsdwarfNe = qs_dwarf_model.run(
        "Ne",
        T=pQ(274.15, "K"),
        T_m=-1,
        S=pQ(34, "permille"),
        p=0.96,
        zeta=pQ(1e-5, "mol/kg"),
        omega=0.3,
    )

    assert_allclose(qsdwarfHe, HE)
    assert_allclose(qsdwarfNe, NE)


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S, p and
# the in-situ temperature T_m as measured, the other parameters fitted within their
# physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_QS_DWARF.csv")
BOUNDS = {"T": (-2, 4), "zeta": (0, 1e-3), "omega": (0, 1)}


def test_fit_dataframe_qs_dwarf_recovers_the_parameters():
    result = qs_dwarf_model.fit_dataframe(
        DATA,
        ["He", "Ne", "Ar", "Kr", "Xe"],
        # initial guesses in the middle of the ranges
        {p: (low + high) / 2 for p, (low, high) in BOUNDS.items()},
        regr_to_fit_bounds=BOUNDS,
        do_warnings=False,
        tqdm_bar=False,
    )
    for parameter in BOUNDS:
        assert result.get_results(parameter) == approx(DATA[parameter].to_numpy())
