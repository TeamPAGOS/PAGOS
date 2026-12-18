from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import ce_model, ce
from pagos.units import pQ


def test_run_ce_with_floats():
    ceHe = ce_model.run("He", T=10, S=20, p=0.96, A=1e-5, F=0.5)
    ceNe = ce_model.run("Ne", T=10, S=20, p=0.96, A=1e-5, F=0.5)

    assert_allclose(ceHe, pQ(1.8390274490560943e-09, "mol_He/kg"))
    assert_allclose(ceNe, pQ(7.802646766422251e-09, "mol_Ne/kg"))


def test_run_ce_with_quantities():
    ceHe = ce_model.run(
        "He",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        F=pQ(0.5, "dimensionless"),
    )
    ceNe = ce_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        F=pQ(0.5, "dimensionless"),
    )

    assert_allclose(ceHe, pQ(1.8390274490560943e-09, "mol_He/kg"))
    assert_allclose(ceNe, pQ(7.802646766422251e-09, "mol_Ne/kg"))


def test_run_ce_with_mixed_inputs():
    ceHe = ce_model.run(
        "He",
        T=10,
        S=pQ(20, "permille"),
        p=0.96,
        A=pQ(1e-5, "mol/kg"),
        F=0.5,
    )
    ceNe = ce_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=20,
        p=pQ(0.96, "atm"),
        A=1e-5,
        F=pQ(0.5, "dimensionless"),
    )

    assert_allclose(ceHe, pQ(1.8390274490560943e-09, "mol_He/kg"))
    assert_allclose(ceNe, pQ(7.802646766422251e-09, "mol_Ne/kg"))


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S and p as
# measured, the other parameters fitted within their physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_CE.csv")
BOUNDS = {"T": (4, 30), "A": (0, 1e-3), "F": (0, 1)}


def test_fit_dataframe_ce_recovers_the_parameters():
    result = ce_model.fit_dataframe(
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
