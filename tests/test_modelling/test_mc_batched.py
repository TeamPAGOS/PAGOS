"""
The Monte Carlo path of fit_dataframe fits all draws at once with pagos.batch_fit;
with logging=True it still fits one problem at a time with lmfit. Both run the same
algorithm (MINPACK's lmdif), so from the same draws they must give the same results.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pagos.modelling
from pagos.builtin_models import ce_model, od_model, pd_model, pr_model, ua_model

ASSETS = Path(__file__).parents[1] / "assets"
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]
RANGES = {"T": (4, 30), "A": (0, 1e-3), "FPR": (0, 1), "FPD": (0, 1), "POD": (0, 1), "beta": (0, 1), "F": (0, 1)}
MODELS = {
    "UA": (ua_model, ["T", "A"]),
    "PR": (pr_model, ["T", "A", "FPR", "beta"]),
    "PD": (pd_model, ["T", "A", "FPD", "beta"]),
    "OD": (od_model, ["T", "A", "POD"]),
    "CE": (ce_model, ["T", "A", "F"]),
}
NMC = 10


def fit_both_ways(name, monkeypatch):
    model, fitted = MODELS[name]
    data = pd.read_csv(ASSETS / f"data_for_{name}.csv")
    bounds = {p: RANGES[p] for p in fitted}

    def run(logging):
        # the same seed, so the same draws
        monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
        return model.fit_dataframe(
            data,
            TRACERS,
            {p: (low + high) / 2 for p, (low, high) in bounds.items()},
            regr_to_fit_bounds=bounds,
            do_warnings=False,
            tqdm_bar=False,
            logging=logging,
            nmc=NMC,
        )

    return model, data, bounds, run(logging=False), run(logging=True)


@pytest.mark.parametrize("name", ["UA", "PD", "OD", "CE"])
def test_batched_mc_fit_gives_the_parameters_of_lmfit(name, monkeypatch):
    _, _, bounds, batched, lmfit = fit_both_ways(name, monkeypatch)
    for p, (low, high) in bounds.items():
        np.testing.assert_allclose(batched.get_results(p), lmfit.get_results(p), rtol=0, atol=1e-6 * (high - low))


def test_batched_mc_fit_gives_the_cost_of_lmfit_for_pr(monkeypatch):
    # In PR, with beta small only A exp(-FPR) is constrained: the cost has flat
    # valleys, and where along one a fit stops (by ftol) depends on rounding.
    # So compare how well the fits explain the drawn data, not the parameters.
    model, data, bounds, batched, lmfit = fit_both_ways("PR", monkeypatch)
    for j in range(len(data)):
        for k in range(NMC):
            # the drawn tracer values and fixed regressors, from lmfit's logs
            logs = lmfit.logslist[k][j]
            drawn = np.array([logs[t][-1] for t in TRACERS])
            measured = data[TRACERS].iloc[j].to_numpy(float)
            costs = []
            for result in (batched, lmfit):
                fitted = {p: result.get_results(p)[j, k] for p in bounds}
                modelled = np.array(
                    [model.model_function.fast(t, S=logs["S"][-1], p=logs["p"][-1], **fitted) for t in TRACERS]
                )
                costs.append(np.sum(((modelled - drawn) / measured) ** 2))
            np.testing.assert_allclose(costs[0], costs[1], rtol=1e-6)
