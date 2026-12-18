"""
The Monte Carlo path of fit_dataframe fits all draws at once with pagos.batch_fit.
lmfit runs the same algorithm (MINPACK's lmdif), so fitting the same drawn inputs one
at a time with TracerModel.fit (which uses lmfit) must give the same results.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pagos.modelling
from pagos.builtin_models import ce_model, od_model, pd_model, pr_model, ua_model

ASSETS = Path(__file__).parents[1] / "assets"
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]
RANGES = {
    "T": (4, 30),
    "A": (0, 1e-3),
    "FPR": (0, 1),
    "FPD": (0, 1),
    "POD": (0, 1),
    "beta": (0, 1),
    "F": (0, 1),
}
MODELS = {
    "UA": (ua_model, ["T", "A"]),
    "PR": (pr_model, ["T", "A", "FPR", "beta"]),
    "PD": (pd_model, ["T", "A", "FPD", "beta"]),
    "OD": (od_model, ["T", "A", "POD"]),
    "CE": (ce_model, ["T", "A", "F"]),
}
NMC = 10


def batched_and_lmfit(name, monkeypatch):
    """The record of a batched MC fit, and the fitted parameters and chi2 of lmfit
    for the same drawn inputs, one row each."""
    model, fitted = MODELS[name]
    data = pd.read_csv(ASSETS / f"data_for_{name}.csv")
    bounds = {p: RANGES[p] for p in fitted}
    initial = {p: (low + high) / 2 for p, (low, high) in bounds.items()}

    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
    draws = model.fit_dataframe(
        data,
        TRACERS,
        initial,
        regr_to_fit_bounds=bounds,
        do_warnings=False,
        tqdm_bar=False,
        nmc=NMC,
    ).get_draws()

    lmfit_params, lmfit_chi2 = [], []
    for (sample, _), row in draws.iterrows():
        result = model.fit(
            fixed_regressors=row["drawn"].drop(TRACERS).to_dict(),
            regressors_to_fit=initial,
            tracers=TRACERS,
            obs_tr=row["drawn"][TRACERS].to_numpy(float),
            # MC fits weight the residuals by the measurement errors, as fits without MC
            obs_tr_errs=data.loc[sample, [f"{t} err" for t in TRACERS]].to_numpy(float),
            regr_to_fit_bounds=bounds,
            comes_from_fit_df=True,
        )
        lmfit_params.append([result.params[p].value for p in fitted])
        lmfit_chi2.append(result.chisqr)
    lmfit = pd.DataFrame(lmfit_params, index=draws.index, columns=fitted)
    return bounds, draws, lmfit, np.array(lmfit_chi2)


@pytest.mark.parametrize("name", ["UA", "PD", "OD", "CE"])
def test_batched_mc_fit_gives_the_parameters_of_lmfit(name, monkeypatch):
    bounds, draws, lmfit, _ = batched_and_lmfit(name, monkeypatch)
    # Where the cost is flat (e.g. PD), where a fit stops depends on rounding,
    # which differs between numpy versions by a few 1e-6 of the bound range.
    for p, (low, high) in bounds.items():
        np.testing.assert_allclose(
            draws["fitted"][p], lmfit[p], rtol=0, atol=1e-5 * (high - low)
        )


def test_batched_mc_fit_gives_the_cost_of_lmfit_for_pr(monkeypatch):
    # In PR, with beta small only A exp(-FPR) is constrained: the cost has flat
    # valleys, and where along one a fit stops (by ftol) depends on rounding.
    # So compare how well the fits explain the drawn data, not the parameters.
    _, draws, _, lmfit_chi2 = batched_and_lmfit("PR", monkeypatch)
    np.testing.assert_allclose(draws["fit"]["chi2"], lmfit_chi2, rtol=1e-6)


@pytest.mark.parametrize("name", ["UA", "PR", "CE"])
def test_batched_mc_fit_gives_the_reduced_chi2(name, monkeypatch):
    # with measurement errors: chi2 per degree of freedom (5 tracers - fitted
    # parameters), as lmfit's redchi of the same fit
    _, draws, _, lmfit_chi2 = batched_and_lmfit(name, monkeypatch)
    nfree = len(TRACERS) - len(MODELS[name][1])
    np.testing.assert_allclose(draws["fit"]["red. chi2"], draws["fit"]["chi2"] / nfree)
    np.testing.assert_allclose(draws["fit"]["red. chi2"], lmfit_chi2 / nfree, rtol=1e-6)
