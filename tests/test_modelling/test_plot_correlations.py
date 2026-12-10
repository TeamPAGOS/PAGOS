"""The plot of the Monte Carlo results of a sample (FitDataFrameResult.plot_correlations)."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

import pagos.modelling
from pagos.builtin_models import od_model, ua_model

matplotlib.use("Agg")  # no windows during the tests

ASSETS = Path(__file__).parents[1] / "assets"
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]


def od_fit(monkeypatch, nmc=50):
    data = pd.read_csv(ASSETS / "data_for_OD.csv").iloc[:2]
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
    return od_model.fit_dataframe(
        data,
        TRACERS,
        {"T": 15, "A": 5e-4, "POD": 0.5},
        regr_to_fit_bounds={"T": (4, 30), "A": (0, 1e-3), "POD": (0, 1)},
        do_warnings=False,
        nmc=nmc,
    )


def test_one_figure_with_the_lower_triangle_and_statistics(monkeypatch):
    fig = od_fit(monkeypatch).plot_correlations(0)
    axes = np.array(fig.axes).reshape(3, 3)
    # diagonal: the parameters; lower triangle: pairs; upper triangle: empty
    assert [axes[i, i].get_title() for i in range(3)] == ["T", "A", "POD"]
    assert all(not axes[i, j].axison for i in range(3) for j in range(3) if j > i)
    assert all(axes[i, j].axison for i in range(3) for j in range(3) if j <= i)
    # the statistics are written in the top right corner
    stats = axes[0, 2].texts[0].get_text()
    assert stats.startswith("Model: od\nSample 0: 50 draws, 0 failed")
    assert "95% in " in stats and "–" in stats
    assert "T [°C]" in stats
    assert "A [10⁻⁴ mol/kg]" in stats
    # units on the axes, none for the dimensionless POD
    assert axes[2, 0].get_xlabel() == "T [°C]"
    assert axes[2, 2].get_xlabel() == "POD"


def test_one_figure_per_sample_if_none_is_given(monkeypatch):
    figures = od_fit(monkeypatch).plot_correlations()
    assert len(figures) == 2


def test_plot_without_monte_carlo_raises():
    data = pd.read_csv(ASSETS / "data_for_UA.csv").iloc[:1]
    result = ua_model.fit_dataframe(data, TRACERS, {"T": 15, "A": 5e-4}, do_warnings=False, tqdm_bar=False)
    with pytest.raises(ValueError, match="after a Monte Carlo fit"):
        result.plot_correlations()
