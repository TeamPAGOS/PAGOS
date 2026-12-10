"""The summary printed at the end of a fit without Monte Carlo (pagos.modelling.fit_summary)."""

from pathlib import Path

import pandas as pd

from pagos.builtin_models import ua_model

ASSETS = Path(__file__).parents[1] / "assets"
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]
DATA = pd.read_csv(ASSETS / "data_for_UA.csv").iloc[:3]
ROW = DATA.iloc[0]


def fit_one(with_errors=True, **kwargs):
    return ua_model.fit(
        fixed_regressors={"S": ROW["S"], "p": ROW["p"] / 1013.25},
        regressors_to_fit={"T": 15, "A": 5e-4},
        tracers=TRACERS,
        obs_tr=ROW[TRACERS].to_numpy(float),
        obs_tr_errs=ROW[[f"{t} err" for t in TRACERS]].to_numpy(float) if with_errors else None,
        **kwargs,
    )


def test_fit_summary_is_printed_and_kept(capsys):
    result = fit_one()
    assert result.summary in capsys.readouterr().out
    # chi2 divided by the degrees of freedom (5 tracers - 2 fitted parameters)
    assert f"red. χ² = {result.chisqr / 3:.2f} (3 degrees of freedom)" in result.summary
    assert "T / °C" in result.summary
    assert "T - A: " in result.summary


def test_fit_summary_is_not_printed_if_not_wanted(capsys):
    result = fit_one(print_summary=False)
    assert capsys.readouterr().out == ""
    assert result.summary.startswith("Fit summary: ua")


def test_fit_summary_without_measurement_errors():
    summary = fit_one(with_errors=False, print_summary=False).summary
    assert "No measurement errors were given" in summary
    assert "red. χ² =" not in summary


def test_fits_from_fit_dataframe_get_one_summary_for_all(capsys):
    result = ua_model.fit_dataframe(DATA, TRACERS, {"T": 15, "A": 5e-4}, do_warnings=False, tqdm_bar=False)
    printed = capsys.readouterr().out
    # printed once, for all samples
    assert printed.count("Fit summary: ua") == 1
    assert result.summary in printed
    assert "3 samples: 3 fits succeeded, 0 failed" in result.summary
    assert "red. χ² (3 dof)" in result.summary
    assert "median over samples (min to max)" in result.summary
