from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import pd_model
from pagos.units import pQ


def test_run_pd_with_floats():
    pdHe = pd_model.run("He", T=10, S=20, p=0.96, A=1e-5, FPD=0.5, beta=0.7)
    pdNe = pd_model.run("Ne", T=10, S=20, p=0.96, A=1e-5, FPD=0.5, beta=0.7)

    assert_allclose(pdHe, pQ(8.446248277205455e-10, "mol_He/kg"))
    assert_allclose(pdNe, pQ(4.788320341532935e-09, "mol_Ne/kg"))


def test_run_pd_with_quantities():
    pdHe = pd_model.run(
        "He",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        FPD=pQ(0.5, "dimensionless"),
        beta=pQ(0.7, "dimensionless"),
    )
    pdNe = pd_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        FPD=pQ(0.5, "dimensionless"),
        beta=pQ(0.7, "dimensionless"),
    )

    assert_allclose(pdHe, pQ(8.446248277205455e-10, "mol_He/kg"))
    assert_allclose(pdNe, pQ(4.788320341532935e-09, "mol_Ne/kg"))


def test_run_pd_with_mixed_inputs():
    pdHe = pd_model.run(
        "He",
        T=10,
        S=pQ(20, "permille"),
        p=0.96,
        A=pQ(1e-5, "mol/kg"),
        FPD=0.5,
        beta=pQ(0.7, "dimensionless"),
    )
    pdNe = pd_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=20,
        p=pQ(0.96, "atm"),
        A=1e-5,
        FPD=pQ(0.5, "dimensionless"),
        beta=0.7,
    )

    assert_allclose(pdHe, pQ(8.446248277205455e-10, "mol_He/kg"))
    assert_allclose(pdNe, pQ(4.788320341532935e-09, "mol_Ne/kg"))


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S and p as
# measured, the other parameters fitted within their physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_PD.csv")
BOUNDS = {"T": (4, 30), "A": (0, 1e-3), "FPD": (0, 1), "beta": (0, 1)}


def test_fit_dataframe_pd_recovers_the_parameters():
    result = pd_model.fit_dataframe(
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
