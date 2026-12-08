from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import od_model
from pagos.units import pQ


def test_run_od_with_floats():
    odHe = od_model.run("He", T=10, S=20, p=0.96, A=1e-5, POD=0.5)
    odNe = od_model.run("Ne", T=10, S=20, p=0.96, A=1e-5, POD=0.5)

    assert_allclose(odHe, pQ(9.590003179179337e-10, "mol_He/kg"))
    assert_allclose(odNe, pQ(4.038202799005727e-09, "mol_Ne/kg"))


def test_run_od_with_quantities():
    odHe = od_model.run(
        "He",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        POD=pQ(0.5, "dimensionless"),
    )
    odNe = od_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        POD=pQ(0.5, "dimensionless"),
    )

    assert_allclose(odHe, pQ(9.590003179179337e-10, "mol_He/kg"))
    assert_allclose(odNe, pQ(4.038202799005727e-09, "mol_Ne/kg"))


def test_run_od_with_mixed_inputs():
    odHe = od_model.run(
        "He",
        T=10,
        S=pQ(20, "permille"),
        p=0.96,
        A=pQ(1e-5, "mol/kg"),
        POD=0.5,
    )
    odNe = od_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=20,
        p=pQ(0.96, "atm"),
        A=1e-5,
        POD=pQ(0.5, "dimensionless"),
    )

    assert_allclose(odHe, pQ(9.590003179179337e-10, "mol_He/kg"))
    assert_allclose(odNe, pQ(4.038202799005727e-09, "mol_Ne/kg"))


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S and p as
# measured, the other parameters fitted within their physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_OD.csv")
BOUNDS = {"T": (4, 30), "A": (0, 1e-3), "POD": (0, 1)}


def test_fit_dataframe_od_recovers_the_parameters():
    result = od_model.fit_dataframe(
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
