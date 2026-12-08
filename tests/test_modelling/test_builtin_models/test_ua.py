from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import ua_model
from pagos.units import pQ


def test_run_ua_with_floats():

    uaHe = ua_model.run("He", T=10, S=20, p=0.96, A=1e-5)
    uaNe = ua_model.run("Ne", T=10, S=20, p=0.96, A=1e-5)

    assert_allclose(uaHe, pQ(1.8656006358358675e-09, "mol_He/kg"))
    assert_allclose(uaNe, pQ(7.894605598011453e-09, "mol_Ne/kg"))


def test_run_ua_with_quantities():

    uaHe = ua_model.run(
        "He",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
    )
    uaNe = ua_model.run(
        "Ne",
        T=pQ(10, "degC"),
        S=pQ(20, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
    )

    assert_allclose(uaHe, pQ(1.8656006358358675e-09, "mol_He/kg"))
    assert_allclose(uaNe, pQ(7.894605598011453e-09, "mol_Ne/kg"))


def test_run_ua_with_mixed_inputs():

    uaHe = ua_model.run("He", T=10, S=pQ(20, "permille"), p=0.96, A=pQ(1e-5, "mol/kg"))
    uaNe = ua_model.run("Ne", T=pQ(10, "degC"), S=20, p=pQ(0.96, "atm"), A=1e-5)

    assert_allclose(uaHe, pQ(1.8656006358358675e-09, "mol_He/kg"))
    assert_allclose(uaNe, pQ(7.894605598011453e-09, "mol_Ne/kg"))


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S and p as
# measured, the other parameters fitted within their physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_UA.csv")
BOUNDS = {"T": (4, 30), "A": (0, 1e-3)}


def test_fit_dataframe_ua_recovers_the_parameters():
    result = ua_model.fit_dataframe(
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

if __name__ == "__main__":
    test_run_ua_with_floats()
