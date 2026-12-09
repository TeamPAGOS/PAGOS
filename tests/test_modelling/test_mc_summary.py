"""The summary printed at the end of a Monte Carlo fit (pagos.modelling.mc_fit_summary)."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pagos.modelling
from pagos.builtin_models import ua_model
from pagos.core import mc, unit_aware
from pagos.gas import abn, calc_Ceq
from pagos.modelling import TracerModel, format_mean_std

ASSETS = Path(__file__).parents[1] / "assets"
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]


@unit_aware({"gas": None, "T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"}, "mol_gas/kg")
def ua_with_loop_mc(gas, T, S, p, A):
    Ceq = 0 * calc_Ceq(gas, T, S, p)
    for _ in range(2):
        Ceq = Ceq + mc(0.01)(calc_Ceq(gas, T, S, p)) / 2
    return Ceq + mc(0.03)(A * abn(gas))


@pytest.mark.parametrize(
    "mean, std, expected",
    [
        (8.6412, 0.5123, "8.64 ± 0.51"),
        (4.479e-4, 1.7e-5, "(4.48 ± 0.17)e-4"),
        (1234.4, 12.3, "1234 ± 12"),
        (2.5e6, 3.1e4, "(2.500 ± 0.031)e6"),
        (5.0, 0.0, "5 ± 0"),
    ],
)
def test_format_mean_std(mean, std, expected):
    assert format_mean_std(mean, std) == expected


def fit(model, n_samples, monkeypatch):
    data = pd.read_csv(ASSETS / "data_for_UA.csv").iloc[:n_samples]
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
    return model.fit_dataframe(
        data,
        TRACERS,
        {"T": 15, "A": 5e-4},
        regr_to_fit_bounds={"T": (4, 30), "A": (0, 1e-3)},
        do_warnings=False,
        nmc=50,
    )


def test_summary_is_printed_and_kept(monkeypatch, capsys):
    result = fit(TracerModel(ua_with_loop_mc), 2, monkeypatch)
    assert result.summary in capsys.readouterr().out
    # the mc() sites are shown as they are written, never by their internal names
    assert "_mc_" not in result.summary
    assert "mc(0.01)(cal...) on line " in result.summary
    assert "mc(0.03)(A *...) on line " in result.summary
    assert "median over samples (min to max)" in result.summary
    # the site in the loop has one factor for both passes
    assert "Structural (WARNING: could cause unwanted correlations in your results!):" in result.summary
    assert "one factor for all passes of the loop on line " in result.summary


def test_summary_of_model_without_mc(monkeypatch):
    result = fit(ua_model, 1, monkeypatch)
    assert "He (drawn)" in result.summary
    assert "Spearman rank correlation ρ between fitted parameters:" in result.summary
    assert "Structural" not in result.summary
    # with one sample, there is nothing to take a median over
    assert "median" not in result.summary
