from pathlib import Path

import pandas as pd
from pint.testing import assert_allclose
from pytest import approx

from pagos.builtin_models import taylor_swift_model
from pagos.units import pQ

HE = pQ(1.3787431898367945e-09, "mol_He/kg")
NE = pQ(8.633044342941973e-09, "mol_Ne/kg")


def test_run_taylor_swift_with_floats():
    swiftHe = taylor_swift_model.run("He", T=1, S=34, p=0.96, A=1e-5, R=0.3)
    swiftNe = taylor_swift_model.run("Ne", T=1, S=34, p=0.96, A=1e-5, R=0.3)

    assert_allclose(swiftHe, HE)
    assert_allclose(swiftNe, NE)


def test_run_taylor_swift_with_quantities():
    quantities = dict(
        T=pQ(1, "degC"),
        S=pQ(34, "permille"),
        p=pQ(0.96, "atm"),
        A=pQ(1e-5, "mol/kg"),
        R=pQ(0.3, "dimensionless"),
    )
    swiftHe = taylor_swift_model.run("He", **quantities)
    swiftNe = taylor_swift_model.run("Ne", **quantities)

    assert_allclose(swiftHe, HE)
    assert_allclose(swiftNe, NE)


def test_run_taylor_swift_with_mixed_inputs():
    swiftHe = taylor_swift_model.run(
        "He", T=pQ(274.15, "K"), S=34, p=pQ(0.96, "atm"), A=1e-5, R=0.3
    )
    swiftNe = taylor_swift_model.run(
        "Ne", T=1, S=pQ(34, "permille"), p=0.96, A=pQ(1e-5, "mol/kg"), R=0.3
    )

    assert_allclose(swiftHe, HE)
    assert_allclose(swiftNe, NE)


# Fitting simulated data (see tests/test_modelling/generate_test_data.py): S and p as
# measured, the other parameters fitted within their physical ranges

DATA = pd.read_csv(Path(__file__).parents[2] / "assets" / "data_for_TAYLOR_SWIFT.csv")
BOUNDS = {"T": (-2, 4), "A": (0, 1e-3), "R": (0, 1)}


def test_fit_dataframe_taylor_swift_recovers_the_parameters():
    result = taylor_swift_model.fit_dataframe(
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
