from __future__ import annotations

import re
import threading
import time
from collections.abc import Callable
from functools import reduce
from inspect import getfullargspec, signature

import numpy as np
import pandas as pd
from lmfit import Parameters, minimize
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter
from tqdm import tqdm

from pagos.batch_fit import VectorisedWithFallback, lmdif
from pagos.core import (
    convert_and_get_magnitude,
    format_units,
    specialise_units,
    unit_aware,
)
from pagos.units import PAGOSQuantity, pQ, ureg

rng = np.random.default_rng()


def param_label(name: str, units) -> str:
    """A parameter's name with its units, e.g. T [°C]; just the name if it has none."""
    return name if units is None or units.dimensionless else f"{name} [{units:~P}]"


def power_and_decimals(mean: float, std: float) -> tuple[int, int]:
    """How to write a mean and standard deviation: the power of ten shared by both
    (0 unless the mean is very large or small), and the number of decimals that
    gives the standard deviation 2 significant figures, e.g. (-4, 2) for
    4.48e-4 ± 0.17e-4."""
    exponent = int(np.floor(np.log10(abs(mean)))) if mean != 0 else 0
    if -2 <= exponent < 4:
        exponent = 0
    decimals = max(0, 1 - int(np.floor(np.log10(std / 10**exponent))))
    return exponent, decimals


def format_mean_std(mean: float, std: float) -> str:
    """A mean and standard deviation, with the standard deviation to 2 significant
    figures, e.g. 8.64 ± 0.51 or (4.48 ± 0.17)e-4."""
    if not (np.isfinite(mean) and np.isfinite(std) and std > 0):
        return f"{mean:.4g} ± {std:.2g}"
    exponent, decimals = power_and_decimals(mean, std)
    mean, std = mean / 10**exponent, std / 10**exponent
    text = f"{mean:.{decimals}f} ± {std:.{decimals}f}"
    return f"({text})e{exponent}" if exponent else text


def median_and_range(values) -> str:
    """One value per sample as its median (min to max), e.g. 0.06 (-0.28 to 0.10);
    a single value as it is. NaN values are ignored; "-" if there are only NaNs."""
    values = np.asarray(values, dtype=float)
    if np.all(np.isnan(values)):
        return "-"
    if len(values) == 1:
        return f"{values[0]:.2f}"
    return f"{np.nanmedian(values):.2f} ({np.nanmin(values):.2f} to {np.nanmax(values):.2f})"


def draw_mc_factors(fast, tracers: list, nmc: int, n_samples: int) -> dict:
    """Draws the factors for the mc() calls of a model, from N(1, relative error).

    Returns:
        dict: {name of the factor: (nmc x s x t) array}, one number per draw, sample and
            tracer, except along the axes the call shares its factor by (see
            pagos.core.mc), where it is drawn once and repeated. 1 for the tracers whose
            equations do not have it.
    """
    full_shape = (nmc, n_samples, len(tracers))
    # {group, or the mc() call itself: (its share, its random numbers from N(0, 1))}
    drawn = {}

    def shape(share):
        return (
            nmc,
            1 if "samples" in share else n_samples,
            1 if "tracers" in share else len(tracers),
        )

    def deviations(key, share):
        if key not in drawn:
            drawn[key] = (share, rng.normal(size=shape(share)))
        elif drawn[key][0] != share:
            raise ValueError(
                f"The mc() calls of the group {key[1]!r} have different values of "
                "share. Give them the same."
            )
        return drawn[key][1]

    factors = {}
    # the sources that every tracer has
    model = fast.mc_sites_of()
    for name, error in model.errors.items():
        share = model.share[name]
        if name in model.groups:
            factor = 1 + error * deviations(model.groups[name], share)
        else:
            factor = rng.normal(loc=1, scale=error, size=shape(share))
        factors[name] = np.broadcast_to(factor, full_shape)
    # those in the equations of single tracers
    for t, tr in enumerate(tracers):
        sites = fast.mc_sites_of(tr)
        for name, error in sites.errors.items():
            if name in model.errors:
                continue
            key = sites.groups.get(name, sites.paths[name])
            factor = 1 + error * deviations(key, sites.share[name])
            column = np.broadcast_to(factor, full_shape)[:, :, t]
            factors.setdefault(name, np.ones(full_shape))[:, :, t] = column
    return factors


def mc_fit_summary(
    draws: pd.DataFrame, model_name: str, units: dict, descriptions: dict, shared: dict
) -> str:
    """The summary of a Monte Carlo fit, from its record of draws (see
    FitDataFrameResult.get_draws). Correlations are calculated within each sample
    (over its draws), then given as the median (min to max) over all samples.

    Args:
        draws (DataFrame): the record of draws
        model_name (str): name of the model function
        units (dict): units of each fitted parameter
        descriptions (dict): {mc factor: description}, from the model's
            .fast.mc_descriptions, and for each column of a factor drawn per tracer.
            Factors without a description are left out (see mc_columns_and_labels)
        shared (dict): {mc factor: why}, from the model's .fast.mc_shared
    """
    fitted = draws["fitted"]
    names = list(fitted.columns)
    by_sample = draws.groupby(level="sample")
    n_samples = by_sample.ngroups
    info = draws["fit", "info"]

    # the sources of uncertainty: drawn inputs that vary within a sample, and mc factors
    labels = {
        (group, c): f"{c} (drawn)" if group == "drawn" else descriptions[c]
        for group, c in draws.columns
        if group == "drawn" or (group == "mc" and c in descriptions)
    }
    varies = by_sample[list(labels)].std().gt(0).any()
    sources = [s for s in labels if varies[s]]

    how = ", median over samples (min to max)" if n_samples > 1 else ""
    lines = [
        f"Monte Carlo fit summary: {model_name}, fitted {', '.join(names)}",
        f"{n_samples} samples x {len(draws) // n_samples} draws = {len(draws)} fits: "
        f"{np.sum(info > 0) - np.sum(info == 5)} converged, {np.sum(info < 0)} failed (model not finite), "
        f"{np.sum(info == 5)} stopped at the maximum number of model evaluations",
        "",
        "Results per sample (mean ± standard deviation of the draws):",
    ]
    stats = fitted.groupby(level="sample").agg(["mean", "std"])
    results = pd.DataFrame(
        {
            param_label(p, units[p]): [
                format_mean_std(m, s) for m, s in stats[p].to_numpy()
            ]
            for p in names
        },
        index=stats.index,
    )
    max_rows = 10
    lines.append(results.head(max_rows).to_string())
    if len(results) > max_rows:
        lines.append(
            f"... and {len(results) - max_rows} more samples (see get_results())"
        )

    if len(names) > 1:
        lines += ["", f"Spearman rank correlation ρ between fitted parameters{how}:"]
        rho = {s: g["fitted"].corr(method="spearman") for s, g in by_sample}
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                lines.append(
                    f"  {a} - {b}: {median_and_range([r.loc[a, b] for r in rho.values()])}"
                )

    lines += [
        "",
        f"Pearson r² between each source of uncertainty and each fitted parameter{how}:",
    ]
    r2 = {
        (s, p): [g[s].corr(g["fitted", p]) ** 2 for _, g in by_sample]
        for s in sources
        for p in names
    }
    label_width = max(len(labels[s]) for s in sources)
    cells = {key: median_and_range(values) for key, values in r2.items()}
    cell_width = max(len(c) for c in [*cells.values(), *names]) + 4
    lines.append(
        "  " + " " * label_width + "".join(f"{p:>{cell_width}}" for p in names)
    )
    for s in sources:
        lines.append(
            f"  {labels[s]:<{label_width}}"
            + "".join(f"{cells[s, p]:>{cell_width}}" for p in names)
        )

    if shared:
        lines += [
            "",
            "Structural (WARNING: could cause unwanted correlations in your results!):",
        ]
        lines += [
            f"  {descriptions[name]}: {why}"
            for name, why in shared.items()
            if name in descriptions
        ]
    return "\n".join(lines)


def fit_summary(results: dict, model_name: str, units: dict, weighted: bool) -> str:
    """The summary of one fit or of a DataFrame of fits, without Monte Carlo.

    Args:
        results (dict): {sample: lmfit result}; one fit is given as {None: result}
        model_name (str): name of the model function
        units (dict): units of each fitted parameter
        weighted (bool): whether the residuals were weighted by measurement errors
            (only then is the reduced chi2 meaningful)
    """
    first = next(iter(results.values()))
    names = [n for n, p in first.params.items() if p.vary]
    one_fit = list(results) == [None]

    def reduced_chi2_text(r) -> str:
        # chi2 / degrees of freedom; not defined without degrees of freedom
        return f"{r.chisqr / r.nfree:.2f}" if r.nfree > 0 else "-"

    def value_text(r, n) -> str:
        param = r.params[n]
        if param.stderr is None:
            return f"{param.value:.4g} (no standard error)"
        return format_mean_std(param.value, param.stderr)

    def correlation(r, a, b) -> float:
        # correl is None when lmfit could not estimate the covariance
        return (r.params[a].correl or {}).get(b, np.nan)

    lines = [f"Fit summary: {model_name}, fitted {', '.join(names)}"]
    if one_fit:
        lines.append(f"{first.message} ({first.nfev} model evaluations)")
        if weighted:
            lines.append(
                f"red. χ² = {reduced_chi2_text(first)} ({first.nfree} degrees of freedom)"
            )
        lines += ["", "Results (value ± standard error):"]
        width = max(len(param_label(n, units[n])) for n in names)
        lines += [
            f"  {param_label(n, units[n]):<{width}}  {value_text(first, n)}"
            for n in names
        ]
    else:
        failed = sum(not r.success for r in results.values())
        lines.append(
            f"{len(results)} samples: {len(results) - failed} fits succeeded, {failed} failed"
        )
        table = {
            param_label(n, units[n]): [value_text(r, n) for r in results.values()]
            for n in names
        }
        if weighted:
            table[f"red. χ² ({first.nfree} dof)"] = [
                reduced_chi2_text(r) for r in results.values()
            ]
        table = pd.DataFrame(table, index=pd.Index(list(results), name="sample"))
        lines += [
            "",
            "Results per sample (value ± standard error):",
            table.head(10).to_string(),
        ]
        if len(table) > 10:
            lines.append(f"... and {len(table) - 10} more samples (see get_results())")

    if not weighted:
        lines += [
            "",
            "No measurement errors were given: the standard errors are estimated from the residuals, and the reduced χ² is not shown.",
        ]

    if len(names) > 1:
        how = "" if one_fit else ", median over samples (min to max)"
        lines += [
            "",
            f"Correlation between fitted parameters (from the covariance matrix){how}:",
        ]
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                values = [correlation(r, a, b) for r in results.values()]
                lines.append(f"  {a} - {b}: {median_and_range(values)}")

    return "\n".join(lines)


def _tick(stop: threading.Event, text: str):
    """Shows that a long calculation is still running: writes `text` followed by
    1, 2, 3, 1, ... dots and the elapsed time on one terminal line, every half second,
    until `stop` is set. Then clears the line. Run in a background thread."""
    start = time.perf_counter()
    n = 0
    line = ""
    # wait() sleeps for 0.5 s, or returns True at once when stop is set
    while not stop.wait(0.5):
        n = n % 3 + 1
        line = f"{text}{'.' * n:<3} ({time.perf_counter() - start:.0f} s)"
        # \r returns to the start of the line, so each line overwrites the last
        print(f"\r{line}", end="", flush=True)
    print("\r" + " " * len(line) + "\r", end="", flush=True)


class FitDataFrameResult:
    def __init__(
        self,
        index: pd.Index,
        regressors_to_fit: list | dict,
        n_mc_draws: int,
    ):
        """Holds results of TracerModel.fit_dataframe, when a Monte Carlo procedure has been performed.

        Args:
            index (Index): `Index` of each `DataFrame` corresponding to one MC draw
            regressors_to_fit (list | dict): Fit parameters
            n_mc_draws (int): Number of MC draws
        """
        self.regressors_to_fit = regressors_to_fit
        self.index = index

        if n_mc_draws:
            self.came_from_mc_procedure = True
            # the fitted parameters of every draw, shape (draws, samples, parameters),
            # in the order of `index` and `regressors_to_fit`. Set by
            # TracerModel._fit_dataframe_mc_batched. (One DataFrame per draw, as
            # without MC, would take far longer to make than the fits themselves.)
            self.mc_params: np.ndarray | None = None
        else:
            self.came_from_mc_procedure = False
            # create only one frame if MC procedure was not performed
            self.mc_frames: list[pd.DataFrame] = [
                pd.DataFrame(
                    index=index,
                    columns=(
                        [
                            name
                            for regressor in regressors_to_fit
                            for name in (regressor, f"{regressor} err")
                        ]
                        + ["red. chi2"]
                    ),
                    dtype=np.float64,
                )
            ]

        # one row per fit of a Monte Carlo procedure, see get_draws
        self.draws: pd.DataFrame | None = None
        # the fit summary, printed at the end of the fit (see mc_fit_summary)
        self.summary: str | None = None
        # units of the fitted parameters (for plots)
        self.units: dict = {}
        # name of the model function (for plots)
        self.model_name: str | None = None

    def get_draws(self) -> pd.DataFrame | None:
        """The record of a Monte Carlo procedure: one row per fit, indexed by
        (sample, draw). The columns are grouped:
        - "drawn": the tracer values and fixed regressors drawn for that fit
        - "mc": the factors of the model's mc() calls (see the model function's
          .fast.mc_descriptions for where each comes from); one column per tracer
          ("_mc_0 He", ...) for a call whose factor is not shared by the tracers
        - "fitted": the fitted parameters (NaN where the fit failed)
        - "fit": chi2 (the sum of the squared residuals, weighted by the measurement
          errors; relative to the measured values if no errors were given), red. chi2
          (chi2 / (number of tracers - number of fitted parameters); NaN if no errors
          were given or there are no degrees of freedom), and MINPACK's info (why the
          fit stopped, see pagos.batch_fit.INFO) and number of model evaluations
        None if no Monte Carlo procedure was performed.
        """
        return self.draws

    def set_results(self, result, j: int, k: int):
        self.mc_frames[k].iloc[j] = result

    def get_results(self, param: str | tuple[str] | None = None):
        """Get the results of a parameter or many parameters after an MC-fitting procedure.

        Args:
            param (str | tuple[str]): The parameter(s) to obtain.

        Returns:
            NDArray | dict[str, NDArray]: (`n` x `m`) array, where `n` is the number of samples that were fitted, and `m` the number of MC draws.
            DataFrame: without MC and with no `param`, the results frame: one column per
                fitted parameter, one "<parameter> err" column with its standard error,
                and a "red. chi2" column with the reduced χ² of each sample's fit (NaN
                if no measurement errors were given, or there are no degrees of freedom).
        """

        def _return(p):
            if self.came_from_mc_procedure:
                i = list(self.regressors_to_fit).index(p)
                return self.mc_params[:, :, i].T
            # without MC: the one results frame
            return self.mc_frames[0][p].to_numpy()

        if param is None:
            if not self.came_from_mc_procedure:
                # without MC: the whole results frame, values and errors
                return self.mc_frames[0]
            # return all fitted parameters if param argument is not given
            return {p: _return(p) for p in self.regressors_to_fit}
        elif isinstance(param, str):
            return _return(param)
        else:
            return {p: _return(p) for p in param}

    def plot_correlations(self, sample=None, bins: int = 40):
        """Plots the Monte Carlo results of one sample: each pair of fitted
        parameters as a 2D histogram (with Spearman's rank correlation ρ), each
        parameter as a histogram, and summary statistics. Failed fits are left out.

        Args:
            sample: the index of the sample in the fitted DataFrame. None: all
                samples, one figure each. Defaults to None.
            bins (int): number of bins along each axis. Defaults to 40.

        Returns:
            Figure | list[Figure]: the figure, or a list of figures if `sample` is None
        """
        if self.draws is None:
            raise ValueError(
                "Correlations can only be plotted after a Monte Carlo fit (fit_dataframe with nmc)."
            )
        if sample is None:
            samples = self.draws.index.get_level_values("sample").unique()
            return [self.plot_correlations(s, bins) for s in samples]

        fitted = self.draws["fitted"].loc[sample]
        n_draws = len(fitted)
        fitted = fitted[np.isfinite(fitted).all(axis=1)]
        params = list(fitted.columns)
        n = len(params)
        rho = fitted.corr(method="spearman")

        blue, red = "#257de0", "#ec4647"
        # light blue (one draw) to dark blue (most draws): no bin with draws is white
        cmap = LinearSegmentedColormap.from_list(
            "pagos_blues", ["#cfe2f8", blue, "#0b2f5c"]
        )

        # text size, readable when printed
        fontsize = 12
        fig, axes = plt.subplots(
            n, n, squeeze=False, figsize=(3 * n + 0.6, 3 * n), layout="constrained"
        )
        for i, py in enumerate(params):  # row: parameter on the y axis
            for j, px in enumerate(params):  # column: parameter on the x axis
                ax = axes[i, j]
                if j > i:
                    # the upper triangle is left for the statistics
                    ax.axis("off")
                    continue
                x = fitted[px].to_numpy()
                xran = np.linspace(x.min(), x.max(), 100)
                if i == j:
                    ax.hist(x, bins=bins, color=blue, density=True)
                    ax.axvline(x.mean(), color=red, lw=1)
                    # gaussian curve using the data's mean and variance
                    ax.plot(
                        xran,
                        np.sqrt(1 / 2 / np.pi / x.std() ** 2)
                        * np.exp(-((xran - x.mean()) ** 2) / 2 / x.std() ** 2),
                        color=red,
                    )

                    ax.set_title(px, fontsize=fontsize)
                    ax.set_yticks([])
                    ax.spines[["top", "right", "left"]].set_visible(False)
                else:
                    y = fitted[py].to_numpy()
                    ax.hist2d(x, y, bins=bins, cmap=cmap, cmin=1)
                    # nσ ellipses of the 2D gaussian with the draws' means and covariance
                    cinv = np.linalg.inv(np.cov(x, y, bias=True))
                    X, Y = np.meshgrid(xran, np.linspace(y.min(), y.max(), 100))
                    dX, dY = X - x.mean(), Y - y.mean()
                    d2 = (
                        cinv[0, 0] * dX**2
                        + 2 * cinv[0, 1] * dX * dY
                        + cinv[1, 1] * dY**2
                    )
                    # 1σ, 2σ, 3σ: d = 1, 2, 3
                    ax.contour(
                        X,
                        Y,
                        d2,
                        levels=[1, 4, 9],
                        colors=red,
                        linewidths=1,
                        linestyles=["solid", "dashed", "dotted"],
                    )
                    # the means, as the lines on the diagonal
                    # (drawn over the ρ label, which could otherwise hide it)
                    ax.plot(
                        x.mean(),
                        fitted[py].mean(),
                        marker="x",
                        color=red,
                        markersize=9,
                        mew=2,
                        zorder=5,
                    )
                    ax.text(
                        0.04,
                        0.94,
                        f"ρ = {rho.loc[px, py]:.2f}",
                        transform=ax.transAxes,
                        fontsize=fontsize,
                        va="top",
                        bbox={
                            "boxstyle": "round,pad=0.2",
                            "fc": "white",
                            "ec": "none",
                            "alpha": 0.8,
                        },
                    )
                    ax.spines[["top", "right"]].set_visible(False)
                    ax.set_ylim(fitted[py].min(), fitted[py].max())
                ax.set_xlim(x.min(), x.max())
                # very small or large numbers get a shared power of ten
                for axis in (ax.xaxis, ax.yaxis):
                    formatter = ScalarFormatter(useMathText=True)
                    formatter.set_powerlimits((-2, 4))
                    axis.set_major_formatter(formatter)
                ax.tick_params(labelsize=fontsize - 1)
                ax.xaxis.offsetText.set_fontsize(fontsize - 1)
                ax.yaxis.offsetText.set_fontsize(fontsize - 1)
                if i == n - 1:
                    ax.set_xlabel(
                        param_label(px, self.units.get(px)), fontsize=fontsize
                    )
                else:
                    ax.tick_params(labelbottom=False)
                if j == 0 and i > 0:
                    ax.set_ylabel(
                        param_label(py, self.units.get(py)), fontsize=fontsize
                    )
                elif i != j:
                    ax.tick_params(labelleft=False)

        stats = [
            f"Model: {self.model_name}",
            f"Sample {sample}: {n_draws} draws, {n_draws - len(fitted)} failed",
        ]
        superscript = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        for p in params:
            values = fitted[p].to_numpy()
            mean, std = values.mean(), values.std(ddof=1)
            low, median, high = np.percentile(values, [2.5, 50, 97.5])
            # every number of p in the same power of ten and decimals as its std
            exponent, decimals = power_and_decimals(mean, std) if std > 0 else (0, 4)
            u = self.units.get(p)
            u_text = [] if u is None or u.dimensionless else [f"{u:~P}"]
            power = [f"10{str(exponent).translate(superscript)}"] if exponent else []
            heading = f"{p} [{' '.join(power + u_text)}]" if power or u_text else p

            def num(v, exponent=exponent, decimals=decimals):
                return f"{v / 10**exponent:.{decimals}f}"

            stats += [
                "",
                heading,
                f"    {num(mean)} ± {num(std)}",
                f"    median {num(median)}, 95% in {num(low)}–{num(high)}",
            ]
        # in the top right corner, over the empty upper triangle (lines aligned left)
        text = axes[0, n - 1].text(
            1,
            1,
            "\n".join(stats),
            transform=axes[0, n - 1].transAxes,
            ha="right",
            va="top",
            multialignment="left",
            fontsize=fontsize,
        )
        # it may reach down over the empty panels below: the layout must not make room for it
        text.set_in_layout(False)
        return fig


def _convert_column(
    values: np.ndarray,
    errors: np.ndarray | None,
    units_column: np.ndarray,
    to_units,
    gas: str | None = None,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Converts one column of data, and its errors, to `to_units`, and returns the
    magnitudes as (values, errors).

    Args:
        values (np.ndarray): values of each sample
        errors (np.ndarray | None): errors of each sample, or None
        units_column (np.ndarray): units of each sample, as text. Samples with the
            same units are converted together.
        to_units: units to convert to
        gas (str | None): generic gas units (e.g. mol_g), in `to_units` or in the
            data, are made specific to this gas

    Errors are converted as differences, (value + error) - value, so that units with
    an offset convert correctly: an error of 1 K is an error of 1 °C, not -272.15 °C.
    """
    values = values.copy()
    errors = None if errors is None else errors.copy()
    to_units = specialise_units(to_units, gas)
    for units in np.unique(units_column):
        rows = units_column == units
        from_units = specialise_units(ureg.Unit(units), gas)
        converted = pQ(values[rows], from_units).to(to_units).magnitude
        if errors is not None:
            errors[rows] = (
                pQ(values[rows] + errors[rows], from_units).to(to_units).magnitude
                - converted
            )
        values[rows] = converted
    return values, errors


def check_guesses_within_bounds(guesses: dict, bounds: dict | None):
    """Raises a ValueError if an initial guess lies outside the bounds of its
    parameter. A fit cannot start there (the batched MC fit would give NaN for every
    draw). The guesses must already be bare numbers in the model's default units in,
    as the bounds are."""
    for name, (low, high) in (bounds or {}).items():
        if name not in guesses:
            continue
        low = -np.inf if low is None else low
        high = np.inf if high is None else high
        if not low <= guesses[name] <= high:
            raise ValueError(
                f"initial guess is outside of fit bounds: {name} = {guesses[name]}, "
                f"bounds ({low}, {high})"
            )


class TracerModel:
    def __init__(
        self,
        model_function: Callable,
        default_units_in: dict | str | None = "default",
        default_units_out: str | None = "default",
        # jacobian: Callable = None,        TODO later?
        # jacobian_units: list[str] = None  TODO later?
    ):
        """Object that holds a function representing a tracer model and its methods,
        including fitting to data and forward modelling given an input.

        Args:
            model_function (Callable): function representing the model
            default_units_in (dict | str | None): units of the input arguments to `model_function` to be **assumed** if none are explicitly given.
                Must be in the same order as the arguments to `model_function`.
                "default": the units of an already `@unit_aware` `model_function` are used.
                None: PAGOS ignores the units of the inputs; they are never converted.
            default_units_out (str | None): the units which the output of `model_function` should be **converted to**.
                "default": the units of an already `@unit_aware` `model_function` are used.
                None: PAGOS ignores the units of the output; it is never converted.
                If `model_function` is already `@unit_aware` and either units argument is not "default",
                it overrides the decorator's units.

        Raises:
            TypeError: if default_units_in is not a dictionary, "default" or None
            ValueError: if default_units_in does not have one entry for every argument to model_function (except the tracer),
                or if `model_function` is not `@unit_aware` and either units argument is "default"
        """

        # check type of default_units_in
        if not (
            isinstance(default_units_in, dict)
            or default_units_in == "default"
            or default_units_in is None
        ):
            raise TypeError('default_units_in must be a dictionary, "default" or None')

        # list of parameters in the model function's signature
        self.modelfunc_params = list(signature(model_function).parameters)

        # if default_units_in did not include None at the start for the
        # tracer parameter, add this in here
        if isinstance(default_units_in, dict):
            if len(default_units_in) == len(self.modelfunc_params) - 1:
                default_units_in = {self.modelfunc_params[0]: None} | default_units_in
            elif len(default_units_in) != len(self.modelfunc_params):
                raise ValueError(
                    "default_units_in should have one entry for every argument to model_function (except the tracer)."
                )

        # Only the normal-mode version of a decorated function has `.fast`. (The units
        # attributes alone are not enough: the fast version has them too.)
        is_decorated = hasattr(model_function, "fast")
        in_is_default = default_units_in == "default"
        out_is_default = default_units_out == "default"

        if not is_decorated and (in_is_default or out_is_default):
            raise ValueError(
                "model_function is not decorated with @unit_aware, so default_units_in and default_units_out must be given (None to ignore the units)."
            )

        # A decorated model function with "default" units is used as it is. Otherwise
        # the original, undecorated function is decorated (again) with the units given;
        # units left as "default" are taken from the decorator.
        if not (in_is_default and out_is_default):
            if in_is_default:
                default_units_in = model_function.default_units_in
            if out_is_default:
                default_units_out = model_function.units_out
            original = model_function.__wrapped__ if is_decorated else model_function
            model_function = unit_aware(default_units_in, default_units_out)(original)

        self.model_function = model_function
        # The units, as pint Units, are stored on the unit-aware function. A model
        # without input units gets None for every parameter, so that the units of any
        # parameter can be looked up by name.
        self.default_units_in = model_function.default_units_in or dict.fromkeys(
            self.modelfunc_params
        )
        self.default_units_out = model_function.units_out

        # initialisation of objective function which will be used for fitting
        def objfunc(
            regressors: Parameters,
            tracers: list,
            obs_tr: np.ndarray,
            obs_tr_errs: np.ndarray,
        ):
            """This is the objective function that will be minimised by
            lmfit.minimize. It is the residual of observed and modelled data.

            Args:
                regressors (Parameters): `Parameters` object holding all fixed and variable regressors to be passed to `minimize` (all non-tracer variables of the model)
                tracers (list): the tracers that will be used (e.g. `['He', 'Ne', 'Ar']`)
                obs_tr (np.ndarray): observed tracer values, in the order of the `tracers` list, stripped of units
                obs_tr_errs (np.ndarray): observed tracer errors, in the order of the `tracers` list, stripped of units
            """

            # unpack parameters
            regr_dict = regressors.valuesdict()

            # the fast version takes and returns bare magnitudes, in the default units
            mod_tr = np.array(
                [self.model_function.fast(tr, **regr_dict) for tr in tracers]
            )
            if obs_tr_errs is not None:
                norm_resid = (mod_tr - obs_tr) / obs_tr_errs
            else:
                norm_resid = mod_tr - obs_tr

            # returns an array of residuals. minimize() will automatically square and sum the elements of the array for the LM algorithm
            return norm_resid

        self.objfunc = objfunc

    def run(
        self,
        *args_to_model_func,
        units_in: dict | str | None = "default",
        units_out: str | None = "default",
        **kwargs_to_model_func,
    ) -> PAGOSQuantity:
        """Run the model function.

        Args:
            *args_to_model_func: arguments to the model function
            units_in (dict | str | None): units of arguments given as bare numbers, by
                parameter name, e.g. `{"T": "K"}`. Parameters not in `units_in` take
                the model's default units. A parameter whose units the model ignores
                (None) is passed to the model as a quantity with the units given here,
                which the model's arithmetic must then cope with.
                "default" or None: nothing is attached, so
                bare numbers take the model's default units. Defaults to "default".
            units_out (str | None): units to convert the result to. "default" or
                None: the result is not converted, and is in the model's default
                units out. Defaults to "default".
            **kwargs_to_model_func: keyword arguments to the model function

        Raises:
            ValueError: if `units_in` names a parameter the model function does not
                have, or a parameter that was given as a quantity (its units would
                then be given twice)

        Returns:
            PAGOSQuantity: result of the model function
        """
        bound = signature(self.model_function).bind(
            *args_to_model_func, **kwargs_to_model_func
        )

        # attach units_in to the arguments given as bare numbers
        if units_in == "default" or units_in is None:
            units_in = {}
        for name, units in units_in.items():
            if name not in self.modelfunc_params:
                raise ValueError(
                    f"units_in names `{name}`, which is not a parameter of the model function ({', '.join(self.modelfunc_params)})."
                )
            # Also for parameters whose units the model ignores (None): the quantity is
            # then passed to the model as it is, and the model's arithmetic must cope
            # with it.
            if name not in bound.arguments:
                continue
            value = bound.arguments[name]
            if hasattr(value, "units"):
                raise ValueError(
                    f"`{name}` already has units ({value}). Give either a bare number with units_in, or a quantity without."
                )
            bound.arguments[name] = pQ(value, units)

        result = self.model_function(*bound.args, **bound.kwargs)

        if units_out == "default" or units_out is None:
            return result
        return result.to(units_out)

    def _fit(
        self,
        fixed_regressors: dict,
        regressors_to_fit: dict,
        tracers: list,
        obs_tr: np.ndarray,
        obs_tr_errs: np.ndarray | None,
        regr_to_fit_bounds: dict | None = None,
    ):
        # The fit itself, for inputs that are already bare magnitudes in
        # self.default_units_in (as fit_dataframe makes them): no unit conversion,
        # bounds check or summary. fit() does those, then calls this.

        # turn regressors dictionary into Parameters object (passed into minimize())
        regr_params_object = Parameters()
        for k in fixed_regressors:
            # add fixed regressor to Parameters object
            regr_params_object.add(k, fixed_regressors[k], vary=False)
        for k in regressors_to_fit:
            # apply bounds to fitted parameters if they are present
            if regr_to_fit_bounds:
                try:
                    _min, _max = regr_to_fit_bounds[k]
                except KeyError:
                    _min, _max = (-np.inf, np.inf)
            else:
                _min, _max = (-np.inf, np.inf)
            # add variable regressor to Parameters object
            regr_params_object.add(
                k, regressors_to_fit[k], vary=True, min=_min, max=_max
            )

        # fit objective function to provided data
        fit_result = minimize(
            self.objfunc,
            regr_params_object,
            args=(tracers, obs_tr, obs_tr_errs),
            # With measurement errors, the standard errors of the fitted parameters
            # follow from them alone, and chi2 tests the model. lmfit's default
            # scales them by sqrt(reduced chi2), which is only meaningful when the
            # errors are unknown (and must be estimated from the residuals).
            scale_covar=obs_tr_errs is None,
        )
        return fit_result

    def fit(
        self,
        fixed_regressors: dict,
        regressors_to_fit: dict,
        tracers: list,
        obs_tr: np.ndarray,
        obs_tr_errs: np.ndarray | None,
        regr_to_fit_bounds: dict | None = None,
        print_summary: bool = True,
    ):
        # print_summary: print the fit summary (kept as .summary on the result either way)
        # Perform pre-conversion of inputs' units to self.default_units_in and always
        # take the value. This is because self.objfunc will expect non-unit-laden inputs
        # that are nevertheless valued as if with units of self.default_units_in.
        # (fit_dataframe converts its data itself and calls _fit directly.)
        fixed_regressors = {
            k: convert_and_get_magnitude(
                v,
                self.default_units_in[k],
                name=k,
                function_name=self.model_function.__name__,
            )
            for k, v in fixed_regressors.items()
        }
        regressors_to_fit = {
            k: convert_and_get_magnitude(
                v,
                self.default_units_in[k],
                name=k,
                function_name=self.model_function.__name__,
            )
            for k, v in regressors_to_fit.items()
        }
        # (fit_dataframe checks this itself, once for all samples)
        check_guesses_within_bounds(regressors_to_fit, regr_to_fit_bounds)

        fitted = self._fit(
            fixed_regressors,
            regressors_to_fit,
            tracers,
            obs_tr,
            obs_tr_errs,
            regr_to_fit_bounds,
        )

        fitted.summary = fit_summary(
            {None: fitted},
            self.model_function.__name__,
            {r: self.default_units_in[r] for r in regressors_to_fit},
            weighted=obs_tr_errs is not None,
        )
        if print_summary:
            print(fitted.summary)
        return fitted

    def fit_dataframe(
        self,
        data: pd.DataFrame,
        tracers: list,
        regressors_to_fit: dict | list,
        regr_to_fit_bounds: dict | None = None,
        do_warnings: bool = True,
        tqdm_bar: bool = True,
        nmc: int = 0,
    ) -> FitDataFrameResult:

        n_samples = data.shape[0]

        # The observations for each fixed regressor as a dictionary of parameter names and an array of values
        # The tracer observations as a matrix [n_tracers] x [n_samples]
        # The tracer observation errors as a matrix [n_tracers] x [n_samples]
        (
            obs_foreach_fixed_regressor,
            errs_foreach_fixed_regressor,
            tracer_obs_matrix,
            tracer_errs_matrix,
        ) = self.prepare_dataframe_for_fitting(
            data, tracers, regressors_to_fit, do_warnings, bool(nmc)
        )

        # the fixed regressors are the parameters which are not fitted, and are also not the tracer parameter (hence [1:])
        fixed_regressors = [
            p for p in self.modelfunc_params[1:] if p not in regressors_to_fit
        ]

        # convert initial guesses for regressors to fit to default_units_in
        regressors_to_fit = {
            k: convert_and_get_magnitude(
                v,
                self.default_units_in[k],
                name=k,
                function_name=self.model_function.__name__,
            )
            for k, v in regressors_to_fit.items()
        }
        check_guesses_within_bounds(regressors_to_fit, regr_to_fit_bounds)

        # prepare mc variations around the values for the tracers and fixed regressors, if Monte Carlo should be performed
        if nmc:
            # varying each (t x s) tracer-sample pairs, nmc times, to get a cube with (t x s x nmc) entries
            if tracer_errs_matrix is not None:
                tracer_obs_cubematrix = np.tile(
                    tracer_obs_matrix, (nmc, 1, 1)
                ) + rng.normal(
                    loc=np.zeros(tracer_obs_matrix.shape),
                    scale=tracer_errs_matrix,
                    size=(nmc, *tracer_obs_matrix.shape),
                )
            else:
                tracer_obs_cubematrix = np.tile(tracer_obs_matrix, (nmc, 1, 1))
            # doing the same with the fixed regressors (but adhering to dictionary structure)
            fixed_regressor_cubedict = {
                r: obs_foreach_fixed_regressor[r]
                + rng.normal(
                    loc=np.zeros(n_samples),
                    scale=errs_foreach_fixed_regressor[r],
                    size=(nmc, n_samples),
                )
                for r in fixed_regressors
            }
            # factors for the model's mc() calls, drawn here, outside the fits
            mc_factor_draws = draw_mc_factors(
                self.model_function.fast, tracers, nmc, n_samples
            )

            # all draws of all samples in one batched fit
            return self._fit_dataframe_mc_batched(
                FitDataFrameResult(data.index, regressors_to_fit, nmc),
                tracers,
                regressors_to_fit,
                regr_to_fit_bounds,
                tracer_obs_cubematrix,
                tracer_obs_matrix,
                tracer_errs_matrix,
                fixed_regressor_cubedict,
                mc_factor_draws,
                tqdm_bar,
            )

        # otherwise just fit the data once, if no MC procedure is requested
        else:
            out_df = FitDataFrameResult(
                index=data.index,
                regressors_to_fit=regressors_to_fit,
                n_mc_draws=0,
            )

            # loading bar, increments on each sample
            if tqdm_bar:
                _range_nsamples = tqdm(range(n_samples))
            else:
                _range_nsamples = range(n_samples)

            # perform fit for every row in the dataframe
            fit_results = {}
            for j in _range_nsamples:
                if tracer_errs_matrix is None:
                    _obs_tr_errs = None
                else:
                    _obs_tr_errs = tracer_errs_matrix[:, j]
                fitresult_j = self._fit(
                    fixed_regressors={
                        r: obs_foreach_fixed_regressor[r][j] for r in fixed_regressors
                    },
                    regressors_to_fit=regressors_to_fit,
                    tracers=tracers,
                    obs_tr=tracer_obs_matrix[:, j],
                    obs_tr_errs=_obs_tr_errs,
                    regr_to_fit_bounds=regr_to_fit_bounds,
                )
                params_out_j = np.array(
                    [
                        [fitresult_j.params[r].value, fitresult_j.params[r].stderr]
                        for r in regressors_to_fit
                    ]
                ).flatten()
                # reduced chi2, only meaningful if the residuals were weighted by
                # measurement errors (as in fit_summary)
                if _obs_tr_errs is not None and fitresult_j.nfree > 0:
                    redchi_j = fitresult_j.chisqr / fitresult_j.nfree
                else:
                    redchi_j = np.nan
                params_out_j = np.append(params_out_j, redchi_j)

                out_df.set_results(params_out_j, j, 0)
                fit_results[data.index[j]] = fitresult_j

            out_df.summary = fit_summary(
                fit_results,
                self.model_function.__name__,
                {r: self.default_units_in[r] for r in regressors_to_fit},
                weighted=tracer_errs_matrix is not None,
            )
            print(out_df.summary)
            return out_df

    def _fit_dataframe_mc_batched(
        self,
        out_dfs: FitDataFrameResult,
        tracers: list,
        regressors_to_fit: dict,
        regr_to_fit_bounds: dict | None,
        tracer_obs_cubematrix: np.ndarray,
        tracer_obs_matrix: np.ndarray,
        tracer_errs_matrix: np.ndarray | None,
        fixed_regressor_cubedict: dict,
        mc_factor_draws: dict,
        show_progress: bool = True,
    ) -> FitDataFrameResult:
        """
        The Monte Carlo fits of fit_dataframe, all draws of all samples in one
        batched fit (pagos.batch_fit.lmdif, the algorithm lmfit uses). Problem
        i = k * n_samples + j is draw k of sample j.
        """
        nmc, n_tracers, n_samples = tracer_obs_cubematrix.shape
        N = nmc * n_samples
        names = list(regressors_to_fit)

        # inputs of every problem, flattened to problem order
        obs = tracer_obs_cubematrix.transpose(0, 2, 1).reshape(N, n_tracers)
        # Residuals are weighted by the measurement errors, as in a fit without MC:
        # each draw is fitted the way the measured data are. The weights decide how
        # far to trust each tracer where they disagree, so they do not count the
        # errors twice. Without errors, the residuals are relative to the measured
        # values instead.
        if tracer_errs_matrix is not None:
            normalisation = np.tile(tracer_errs_matrix.T, (nmc, 1))
        else:
            normalisation = np.tile(tracer_obs_matrix.T, (nmc, 1))
        fixed = {r: values.reshape(N) for r, values in fixed_regressor_cubedict.items()}
        # {factor: (N x t) array}, in problem order like obs
        factors = {
            name: draws.reshape(N, n_tracers) for name, draws in mc_factor_draws.items()
        }

        bounds = regr_to_fit_bounds or {}
        lower = np.array(
            [bounds.get(r, (-np.inf, np.inf))[0] for r in names], dtype=float
        )
        upper = np.array(
            [bounds.get(r, (-np.inf, np.inf))[1] for r in names], dtype=float
        )
        p0 = np.tile([regressors_to_fit[r] for r in names], (N, 1)).astype(float)

        model = VectorisedWithFallback(self.model_function.fast)
        # the names of the factors that each tracer takes
        names_of = [self.model_function.fast.mc_sites_of(tr).errors for tr in tracers]

        def residuals(p, idx):
            kwargs = {r: values[idx] for r, values in fixed.items()} | {
                r: p[:, i] for i, r in enumerate(names)
            }
            # each tracer with its own column of the mc() factors
            mod = np.column_stack(
                [
                    model(
                        tr,
                        **kwargs,
                        **{name: factors[name][idx, t] for name in names_of[t]},
                    )
                    for t, tr in enumerate(tracers)
                ]
            )
            return (mod - obs[idx]) / normalisation[idx]

        # All the fits run in one call, so their progress cannot be counted. Instead, a
        # ticker in a background thread shows that they are still running (see _tick).
        stop = threading.Event()
        ticker = threading.Thread(
            target=_tick, args=(stop, "Monte Carlo fitting"), daemon=True
        )
        if show_progress:
            ticker.start()
        try:
            result = lmdif(residuals, p0, lower, upper)
        finally:
            stop.set()
            if show_progress:
                ticker.join()

        # fits where the model was not finite give NaN (as ValueErrors and
        # OverflowErrors do in a fit with lmfit)
        failed = result.info < 0
        params = np.where(failed[:, None], np.nan, result.p)
        # problem i = k * n_samples + j is draw k of sample j
        out_dfs.mc_params = params.reshape(nmc, n_samples, len(names))

        # the record of the mc() factors, and what to call them in the summary
        mc_columns, mc_descriptions, mc_shared = self._record_mc_factors(
            factors, tracers
        )

        # chi2 per degree of freedom, as in a fit without MC: only meaningful with
        # measurement errors, and if there are degrees of freedom
        chi2 = np.sum(result.residuals**2, axis=1)
        nfree = n_tracers - len(names)
        if tracer_errs_matrix is not None and nfree > 0:
            red_chi2 = chi2 / nfree
        else:
            red_chi2 = np.full(N, np.nan)

        # the record of every fit: what went in, and what came out
        sample_index = out_dfs.index
        groups = {
            "drawn": {t: obs[:, i] for i, t in enumerate(tracers)} | fixed,
            "mc": mc_columns,
            "fitted": {r: params[:, i] for i, r in enumerate(names)},
            "fit": {
                "chi2": chi2,
                "red. chi2": red_chi2,
                "info": result.info,
                "nfev": result.nfev,
            },
        }
        out_dfs.draws = pd.DataFrame(
            {
                (group, column): values
                for group, columns in groups.items()
                for column, values in columns.items()
            },
            index=pd.MultiIndex.from_arrays(
                [np.tile(sample_index, nmc), np.repeat(np.arange(nmc), n_samples)],
                names=["sample", "draw"],
            ),
        ).sort_index()

        out_dfs.units = {r: self.default_units_in[r] for r in names}
        out_dfs.model_name = self.model_function.__name__
        out_dfs.summary = mc_fit_summary(
            out_dfs.draws,
            self.model_function.__name__,
            out_dfs.units,
            mc_descriptions,
            mc_shared,
        )
        print(out_dfs.summary)
        return out_dfs

    def _record_mc_factors(self, factors: dict, tracers: list) -> tuple:
        """The columns of the mc() factors in the record of draws: one per factor, or
        per factor and tracer ("_mc_0 He") where it is drawn for each tracer.

        Returns:
            tuple: three dicts, {column: factors}, {column: description} and {column:
                why its factor is used several times}. Of a group of mc() calls, which
                vary together, only the first has a description.
        """
        fast = self.model_function.fast
        model = fast.mc_sites_of()
        columns = {}
        descriptions, shared = dict(model.descriptions), dict(model.shared)
        groups = {}  # {(group, tracer): its columns}

        def add(column, name, values, sites, tracer=None):
            columns[column] = values
            if name in sites.shared and name not in model.shared:
                shared[column] = sites.shared[name]
            members = groups.setdefault((sites.groups.get(name, column), tracer), [])
            members.append(column)
            if len(members) > 1:
                descriptions.pop(column, None)
            else:
                descriptions[column] = sites.descriptions[name]
                if tracer is not None:
                    descriptions[column] += f", {tracer}"

        for name, values in factors.items():
            if name in model.errors and "tracers" in model.share[name]:
                add(name, name, values[:, 0], model)
                continue
            for t, tr in enumerate(tracers):
                sites = fast.mc_sites_of(tr)
                if name in sites.errors:
                    add(f"{name} {tr}", name, values[:, t], sites, tr)

        for members in groups.values():
            if len(members) > 1:
                descriptions[members[0]] += f" (varies with {', '.join(members[1:])})"
        return columns, descriptions, shared

    def prepare_dataframe_for_fitting(
        self,
        data: pd.DataFrame,
        tracers: list,
        regressors_to_fit: dict | list,
        do_warnings: bool = True,
        mc_active: bool = False,
    ):
        """Mostly just parsing the dataframe's columns, kept separate from fit_dataframe for readability"""

        n_samples = data.shape[0]
        n_tracers = len(tracers)

        tracer_obs_matrix = np.empty((n_tracers, n_samples), dtype=np.float64)
        tracer_errs_matrix = np.empty((n_tracers, n_samples), dtype=np.float64)
        # units of each tracer's samples, as text; None if there is no units column
        tracer_units: list[np.ndarray | None] = [None] * n_tracers

        # the fixed regressors are the parameters which are not fitted, and are also not the tracer parameter (hence [1:])
        fixed_regressors = [
            p for p in self.modelfunc_params[1:] if p not in regressors_to_fit
        ]
        obs_foreach_fixed_regressor: dict[str, np.typing.NDArray[np.float64]] = {}
        errs_foreach_fixed_regressor: dict[str, np.typing.NDArray[np.float64]] = {}
        units_foreach_fixed_regressor: dict[str, np.ndarray | None] = {}
        headers = data.columns.to_list()

        (
            warn_no_tr_errs,
            warn_many_tr_errs,
            warn_no_tr_units,
            warn_many_tr_units,
            warn_no_fr,
            warn_many_fr,
            warn_no_fr_errs,
            warn_many_fr_errs,
            warn_no_fr_units,
            warn_many_fr_units,
        ) = [], [], [], [], [], [], [], [], [], []

        # this loop is in TRACER ORDER, which the tracer observation matrices must also obey!
        for i, tracername in enumerate(tracers):
            # find the occurrences of the tracer name
            tracerpattern = rf"(\s|^)({re.escape(tracername)})(\s|$)"
            where_tracername = [
                index
                for index, item in enumerate(headers)
                if re.search(tracerpattern, item)
            ]

            # find the occurrences of an error indicator
            errorpattern = r"(\s|^)(err|errs|error|errors|uncertainty|uncertainties|sigma|sigmas|err\.|err\.s|Err|Errs|Error|Errors|Uncertainty|Uncertainties|Sigma|Sigmas|Err\.|Err\.s)(\s|$)"
            where_error = [
                index
                for index, item in enumerate(headers)
                if re.search(tracerpattern, item) and re.search(errorpattern, item)
            ]

            if len(where_error) == 0:
                tracer_err_index = None
                if do_warnings:
                    warn_no_tr_errs.append(tracername)
            else:
                tracer_err_index = where_error[0]
                if len(where_error) > 1 and do_warnings:
                    warn_many_tr_errs.append((tracername, headers[tracer_err_index]))

            # find the occurrences of a unit indicator
            unitpattern = r"(?:\b|_)(unit|units|dim|dims|dimension|dimensions|dim\.|dim\.s|Unit|Units|Dim|Dims|Dimension|Dimensions|Dim\.|Dim\.s)(?=\b|_)"
            where_unit = [
                index
                for index, item in enumerate(headers)
                if re.search(tracerpattern, item) and re.search(unitpattern, item)
            ]
            if len(where_unit) == 0:
                tracer_unit_index = None
                if do_warnings and self.default_units_out is not None:
                    warn_no_tr_units.append(tracername)
            else:
                # A fit works on plain numbers in the model's units, so the data's
                # units must be converted to them: impossible if the model ignores them
                if self.default_units_out is None:
                    raise ValueError(
                        f"The data gives units for {tracername} (column {headers[where_unit[0]]}), but the model ignores the units of its output (None). A fit works on plain numbers in the model's units, so these units cannot be used: give the model units for its output, or remove the units column."
                    )
                tracer_unit_index = where_unit[0]
                if len(where_unit) > 1 and do_warnings:
                    warn_many_tr_units.append((tracername, headers[tracer_unit_index]))

            # remove the error and unit indices from the tracer indices so we are (hopefully) left with only the index of the tracer amount
            where_tracername = np.setdiff1d(
                np.setdiff1d(where_tracername, where_error), where_unit
            )
            if len(where_tracername) == 0:
                raise KeyError(f"No column was found for the tracer {tracername}.")
            else:
                tracername_index = where_tracername[0]
                if len(where_tracername) > 1 and do_warnings:
                    warn_many_tr_errs.append((tracername, headers[tracername_index]))

            # fill out tracer observation matrices with observations, errors and units
            tracer_obs_matrix[i] = data[headers[tracername_index]].to_numpy()
            if tracer_err_index is not None:
                tracer_errs_matrix[i] = data[headers[tracer_err_index]].to_numpy()
            else:
                # -1 will be interpreted later as "set to None"
                tracer_errs_matrix[i] = np.full(len(data), -1, dtype="float64")
            if tracer_unit_index is not None:
                tracer_units[i] = data[headers[tracer_unit_index]].to_numpy()
        if np.any(tracer_errs_matrix < 0):
            tracer_errs_matrix = None

        for parname in fixed_regressors:
            # find the occurrences of the parameter name
            parpattern = rf"(\s|^)({re.escape(parname)})(\s|$)"
            where_parname = [
                index
                for index, item in enumerate(headers)
                if re.search(parpattern, item)
            ]

            if len(where_parname) == 0:
                warn_no_fr.append(parname)

            # find the occurrences of an error indicator
            errorpattern = r"(\s|^)(err|errs|error|errors|uncertainty|uncertainties|sigma|sigmas|err\.|err\.s|Err|Errs|Error|Errors|Uncertainty|Uncertainties|Sigma|Sigmas|Err\.|Err\.s)(\s|$)"
            where_error = [
                index
                for index, item in enumerate(headers)
                if re.search(parpattern, item) and re.search(errorpattern, item)
            ]
            if len(where_error) == 0:
                par_err_index = None
                if do_warnings:
                    warn_no_fr_errs.append(parname)
            else:
                par_err_index = where_error[0]
                if len(where_error) > 1 and do_warnings:
                    warn_many_fr_errs.append((parname, headers[par_err_index]))

            # find the occurrences of a unit indicator
            unitpattern = r"(?:\b|_)(unit|units|dim|dims|dimension|dimensions|dim\.|dim\.s|Unit|Units|Dim|Dims|Dimension|Dimensions|Dim\.|Dim\.s)(?=\b|_)"
            where_unit = [
                index
                for index, item in enumerate(headers)
                if re.search(parpattern, item) and re.search(unitpattern, item)
            ]
            if len(where_unit) == 0:
                par_unit_index = None
                if do_warnings and self.default_units_in[parname] is not None:
                    warn_no_fr_units.append(
                        (parname, format_units(self.default_units_in[parname]))
                    )
            else:
                # A fit works on plain numbers in the model's units, so the data's
                # units must be converted to them: impossible if the model ignores them
                if self.default_units_in[parname] is None:
                    raise ValueError(
                        f"The data gives units for {parname} (column {headers[where_unit[0]]}), but the model ignores the units of {parname} (None). A fit works on plain numbers in the model's units, so these units cannot be used: give the model units for {parname}, or remove the units column."
                    )
                par_unit_index = where_unit[0]
                if len(where_unit) > 1 and do_warnings:
                    warn_many_fr_units.append((parname, headers[par_unit_index]))

            # remove the error and unit indices from the parameter name indices so we are (hopefully) left with only the index of the parameter name
            where_parname = np.setdiff1d(
                np.setdiff1d(where_parname, where_error), where_unit
            )
            if len(where_parname) == 0:
                raise KeyError(
                    f"No column was found for the observed parameter {parname}."
                )
            else:
                parname_index = where_parname[0]
                if len(where_parname) > 1 and do_warnings:
                    warn_many_fr.append((parname, headers[parname_index]))

            # append the fixed regressor data, errors and units to the external dictionaries
            obs_foreach_fixed_regressor[parname] = data[
                headers[parname_index]
            ].to_numpy()
            if par_err_index is not None:
                errs_foreach_fixed_regressor[parname] = data[
                    headers[par_err_index]
                ].to_numpy()
            else:
                errs_foreach_fixed_regressor[parname] = np.full(
                    len(data), 0, dtype="float64"
                )
            if par_unit_index is not None:
                units_foreach_fixed_regressor[parname] = data[
                    headers[par_unit_index]
                ].to_numpy()
            else:
                units_foreach_fixed_regressor[parname] = None

        # print warnings
        # fmt: off
        def _gen_warnclause(x):
            # only used for generating warning messages
            # returns a string that looks like "a, b, c and d" for x = ['a', 'b', 'c', 'd']
            if len(x) == 1:
                return x[0]
            else:
                return (reduce(lambda result, current: result + ", " + current, x[:-1]) + " and " + x[-1])

        if warn_no_tr_errs: print(f"FIT WARNING: No columns found for the error on {_gen_warnclause(warn_no_tr_errs)}, setting all such errors to zero.")
        if warn_many_tr_errs: print(f"FIT WARNING: Multiple columns found for the error on {_gen_warnclause([w[0] for w in warn_many_tr_errs])}, taking {_gen_warnclause([w[1] for w in warn_many_tr_errs])}.")
        if warn_no_tr_units: print(f"FIT WARNING: No columns found for the unit on {_gen_warnclause(warn_no_tr_units)}, assuming the default units of the function return ({format_units(self.default_units_out)}).")
        if warn_many_tr_units: print(f"FIT WARNING: Multiple columns found for the unit of {_gen_warnclause([w[0] for w in warn_many_tr_units])}, taking {_gen_warnclause([w[1] for w in warn_many_tr_units])}.")
        if warn_no_fr: print(f"FIT WARNING: No column was found for the parameter {_gen_warnclause(warn_no_fr)}, which should be set by observation.")
        if warn_many_fr: print(f"FIT WARNING: Multiple columns found for the parameter {_gen_warnclause([w[0] for w in warn_many_fr])}, taking {_gen_warnclause([w[1] for w in warn_many_fr])}.")
        if warn_no_fr_units: print(f"FIT WARNING: No columns found for the unit of {_gen_warnclause([w[0] for w in warn_no_fr_units])}, assuming the default units in for the function ({_gen_warnclause([w[1] for w in warn_no_fr_units])}).")
        if warn_many_fr_units: print(f"FIT WARNING: Multiple columns found for the unit of {_gen_warnclause([w[0] for w in warn_many_fr_units])}, taking {_gen_warnclause([w[1] for w in warn_many_fr_units])}.")
        if mc_active:
            if warn_no_fr_errs: print(f"MC WARNING: No columns found for the error on {_gen_warnclause(warn_no_fr_errs)}, setting all such errors to zero.")
            if warn_many_fr_errs: print(f"MC WARNING: Multiple columns found for the error on {_gen_warnclause([w[0] for w in warn_many_fr_errs])}, taking {_gen_warnclause([w[1] for w in warn_many_fr_errs])}.")
        # fmt: on

        # convert all tracer inputs to default_units_out, specific to each tracer
        # (loop in TRACER ORDER)
        for i, tracer in enumerate(tracers):
            if tracer_units[i] is not None:
                errs = None if tracer_errs_matrix is None else tracer_errs_matrix[i]
                tracer_obs_matrix[i], errs = _convert_column(
                    tracer_obs_matrix[i],
                    errs,
                    tracer_units[i],
                    self.default_units_out,
                    gas=tracer,
                )
                if tracer_errs_matrix is not None:
                    tracer_errs_matrix[i] = errs

        # convert all fixed regressor inputs to default_units_in
        for r in fixed_regressors:
            if units_foreach_fixed_regressor[r] is not None:
                obs_foreach_fixed_regressor[r], errs_foreach_fixed_regressor[r] = (
                    _convert_column(
                        obs_foreach_fixed_regressor[r],
                        errs_foreach_fixed_regressor[r],
                        units_foreach_fixed_regressor[r],
                        self.default_units_in[r],
                    )
                )

        return (
            obs_foreach_fixed_regressor,
            errs_foreach_fixed_regressor,
            tracer_obs_matrix,
            tracer_errs_matrix,
        )
