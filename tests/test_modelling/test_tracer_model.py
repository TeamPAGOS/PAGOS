"""Tests of TracerModel: its construction (units) and fitting."""

import numpy as np
import pandas as pd
from pint.testing import assert_allclose
import pytest
from pytest import approx, raises

import pagos.modelling
from pagos.core import mc, unit_aware
from pagos.gas import abn, calc_Ceq
from pagos.modelling import TracerModel
from pagos.units import pQ, ureg

UNITS_IN = {"T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"}
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]


# example model: unfractionated excess air model
def ua(gas, T, S, p, A):
    return calc_Ceq(gas, T, S, p) + A * abn(gas)


def decorated_ua():
    """A new @unit_aware version of ua, so that tests do not share one"""
    return unit_aware({"gas": None} | UNITS_IN, "mol_g/kg")(ua)


ua_model = TracerModel(ua, UNITS_IN, "mol_g/kg")

He_in_default_units = pQ(1.9421160225341956e-09, "mol_He/kg")  # T=10, S=20, p=1, A=1e-5


# Construction


def test_plain_function_is_decorated_with_the_units_given():
    assert ua_model.default_units_in == {
        "gas": None,
        "T": ureg.Unit("degC"),
        "S": ureg.Unit("permille"),
        "p": ureg.Unit("atm"),
        "A": ureg.Unit("mol/kg"),
    }
    assert ua_model.default_units_out == ureg.Unit("mol_g/kg")
    assert_allclose(ua_model.run("He", 10, 20, 1, 1e-5), He_in_default_units)


def test_plain_function_without_units_raises():
    with raises(ValueError, match="not decorated"):
        TracerModel(ua)


def test_decorated_function_is_used_as_it_is():
    ua_decorated = decorated_ua()
    assert TracerModel(ua_decorated).model_function is ua_decorated


def test_units_given_override_the_decorator():
    ua_decorated = decorated_ua()
    model = TracerModel(ua_decorated, UNITS_IN | {"T": "K"})
    assert model.default_units_in["T"] == ureg.Unit("K")
    # default_units_out was "default": taken from the decorator
    assert model.default_units_out == ureg.Unit("mol_g/kg")
    assert_allclose(model.run("He", 283.15, 20, 1, 1e-5), He_in_default_units)


def test_overriding_units_does_not_change_the_decorated_function():
    ua_decorated = decorated_ua()
    # creating the model decorates ua (ua_decorated.__wrapped__) again, with T in K
    _model_with_T_in_K = TracerModel(ua_decorated, UNITS_IN | {"T": "K"})
    # Ne is rewritten only now, after the override: it must still use degC
    assert_allclose(
        ua_decorated("Ne", 10, 20, 1, 1e-5),
        TracerModel(ua, UNITS_IN, "mol_g/kg").run("Ne", 10, 20, 1, 1e-5),
    )


def test_none_means_no_units():
    model = TracerModel(ua, None, None)
    assert model.default_units_in == dict.fromkeys(["gas", "T", "S", "p", "A"])
    assert model.default_units_out is None
    assert model.run("He", 10, 20, 1, 1e-5) == approx(He_in_default_units.magnitude)


def test_none_for_units_out_of_a_decorated_function():
    # units_out=None converts nothing, but the inputs keep their default units, so the
    # result has the units the calculation gives (here those of the decorator)
    model = TracerModel(decorated_ua(), default_units_out=None)
    assert model.default_units_in["T"] == ureg.Unit("degC")
    assert_allclose(model.run("He", 10, 20, 1, 1e-5), He_in_default_units)


def test_lambda_model_function_raises():
    with raises(TypeError, match="Define it with `def`"):
        TracerModel(lambda gas, T: T, None, None)


def test_default_units_in_of_the_wrong_type_raises():
    with raises(TypeError):
        TracerModel(ua, "degC", "mol_g/kg")


def test_default_units_in_with_missing_parameters_raises():
    with raises(ValueError, match="one entry for every argument"):
        TracerModel(ua, {"T": "degC"}, "mol_g/kg")


# Fitting


def model_data(T, S, p, A) -> pd.DataFrame:
    """Tracer concentrations from the model itself (in default units), so that the
    fitted T and A must equal the true ones"""
    data = pd.DataFrame({"S": S, "p": p})
    for tracer in TRACERS:
        data[tracer] = [
            ua_model.model_function.fast(tracer, *args) for args in zip(T, S, p, A)
        ]
        data[f"{tracer} err"] = data[tracer] * 0.01
    return data


T_TRUE = np.array([5.0, 10.0, 15.0])
A_TRUE = np.array([1e-5, 1e-4, 5e-4])
DATA = model_data(T_TRUE, [0.0, 20.0, 35.0], [0.95, 1.0, 1.05], A_TRUE)


def test_fit_recovers_the_parameters():
    obs = DATA.loc[1, TRACERS].to_numpy(dtype=float)
    result = ua_model.fit(
        fixed_regressors={"S": 20, "p": 1},
        regressors_to_fit={"T": 5, "A": 5e-5},
        tracers=TRACERS,
        obs_tr=obs,
        obs_tr_errs=obs * 0.01,
    )
    assert result.params["T"].value == approx(10)
    assert result.params["A"].value == approx(1e-4)


def test_fit_with_quantities():
    # the same fit, with the regressors and initial guesses given in other units
    obs = DATA.loc[1, TRACERS].to_numpy(dtype=float)
    result = ua_model.fit(
        fixed_regressors={"S": pQ(20, "g/kg"), "p": pQ(1013.25, "hPa")},
        regressors_to_fit={"T": pQ(278.15, "K"), "A": pQ(5e-2, "mmol/kg")},
        tracers=TRACERS,
        obs_tr=obs,
        obs_tr_errs=obs * 0.01,
    )
    # results are in the default units (degC, mol/kg)
    assert result.params["T"].value == approx(10)
    assert result.params["A"].value == approx(1e-4)


def test_standard_errors_follow_from_the_measurement_errors():
    # exact data (chi2 = 0): the standard errors must still come from the
    # measurement errors, and double when they double (not scaled by chi2)
    obs = DATA.loc[1, TRACERS].to_numpy(dtype=float)

    def stderr_of_T(relative_error):
        result = ua_model.fit(
            fixed_regressors={"S": 20, "p": 1},
            regressors_to_fit={"T": 5, "A": 5e-5},
            tracers=TRACERS,
            obs_tr=obs,
            obs_tr_errs=obs * relative_error,
        )
        return result.params["T"].stderr

    assert stderr_of_T(0.01) > 0.1
    assert stderr_of_T(0.02) == approx(2 * stderr_of_T(0.01), rel=1e-3)


def test_fit_dataframe_recovers_the_parameters():
    result = ua_model.fit_dataframe(
        DATA, TRACERS, {"T": 10, "A": 1e-4}, do_warnings=False, tqdm_bar=False
    )
    assert result.get_results("T") == approx(T_TRUE)
    assert result.get_results("A") == approx(A_TRUE)


def test_initial_guess_outside_the_bounds_raises():
    obs = DATA.loc[1, TRACERS].to_numpy(dtype=float)
    with raises(ValueError, match="initial guess is outside of fit bounds: T = 5"):
        ua_model.fit(
            fixed_regressors={"S": 20, "p": 1},
            regressors_to_fit={"T": 5, "A": 5e-5},
            tracers=TRACERS,
            obs_tr=obs,
            obs_tr_errs=obs * 0.01,
            regr_to_fit_bounds={"T": (8, 30)},
        )
    # with and without MC; the guess is compared in the model's default units
    for nmc in [0, 10]:
        with raises(ValueError, match="initial guess is outside of fit bounds: A = 0.01"):
            ua_model.fit_dataframe(
                DATA,
                TRACERS,
                {"T": 10, "A": pQ(10, "mmol/kg")},
                regr_to_fit_bounds={"A": (0, 1e-3)},
                do_warnings=False,
                tqdm_bar=False,
                nmc=nmc,
            )


def test_initial_guess_on_a_bound_is_allowed():
    result = ua_model.fit_dataframe(
        DATA,
        TRACERS,
        {"T": 10, "A": 0},
        regr_to_fit_bounds={"A": (0, None)},
        do_warnings=False,
        tqdm_bar=False,
    )
    assert result.get_results("A") == approx(A_TRUE)


def test_fit_dataframe_with_units_columns():
    # the same data with Ne in ccSTP/g and p in mbar
    data = DATA.copy()
    for column in ["Ne", "Ne err"]:
        data[column] = pQ(DATA[column].to_numpy(), "mol_Ne/kg").to("ccSTP_Ne/g").magnitude
    data["Ne unit"] = "ccSTP_g/g"
    data["p"] = pQ(DATA["p"].to_numpy(), "atm").to("mbar").magnitude
    data["p unit"] = "mbar"
    result = ua_model.fit_dataframe(
        data, TRACERS, {"T": 10, "A": 1e-4}, do_warnings=False, tqdm_bar=False
    )
    assert result.get_results("T") == approx(T_TRUE)
    assert result.get_results("A") == approx(A_TRUE)


def test_errors_in_units_with_an_offset_are_converted_as_differences():
    # T given in K with an error of 0.1 K: in degC, the error is still 0.1
    data = DATA.copy()
    data["T"] = T_TRUE + 273.15
    data["T err"] = 0.1
    data["T unit"] = "K"
    obs, errs, _, _ = ua_model.prepare_dataframe_for_fitting(
        data, TRACERS, ["A"], do_warnings=False
    )
    assert obs["T"] == approx(T_TRUE)
    assert errs["T"] == approx([0.1, 0.1, 0.1])


def test_units_column_for_a_model_without_units_raises():
    data = DATA.copy()
    data["p unit"] = "atm"
    with raises(ValueError, match="ignores the units of p"):
        TracerModel(ua, None, None).prepare_dataframe_for_fitting(
            data, TRACERS, ["T", "A"], do_warnings=False
        )


# Monte Carlo with mc() inside the model


@unit_aware({"gas": None} | UNITS_IN, "mol_g/kg")
def ua_with_mc(gas, T, S, p, A):
    # one factor for all tracers and samples of a draw
    return calc_Ceq(gas, T, S, p) + A * mc(0.05, share="both")(abn(gas))


def test_fit_dataframe_with_mc_in_the_model(monkeypatch):
    # a fixed random generator, so that the test cannot fail by chance
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))

    # exact data and no error columns: only the factor of mc() varies between draws
    T_true, A_true = np.array([8.0, 20.0]), np.array([2e-4, 7e-4])
    data = pd.DataFrame({"S": [10.0, 30.0], "p": [0.98, 1.01]})
    for tracer in TRACERS:
        data[tracer] = [
            ua_with_mc.fast(tracer, *args)
            for args in zip(T_true, data["S"], data["p"], A_true)
        ]

    result = TracerModel(ua_with_mc).fit_dataframe(
        data, TRACERS, {"T": 15, "A": 5e-4}, do_warnings=False, tqdm_bar=False, nmc=50
    )
    T, A = result.get_results("T"), result.get_results("A")  # samples x draws

    # In each draw, A * factor = A_true, and T is unaffected
    assert T == approx(np.tile(T_true[:, None], 50))
    factors = A_true[:, None] / A
    # one factor per draw, the same for both samples
    assert factors[0] == approx(factors[1])
    # the factors come from N(1, 0.05)
    assert factors[0].mean() == approx(1, abs=0.03)
    assert factors[0].std() == approx(0.05, abs=0.015)


@unit_aware({"gas": None}, "mol_g/mol")
def half_abundance_with_mc(gas):
    # one factor for all tracers, so that A * (factor_1 + factor_2) / 2 = A_true
    return mc(0.05, share="t")(abn(gas)) / 2


@unit_aware({"gas": None} | UNITS_IN, "mol_g/kg")
def ua_with_two_mc_calls(gas, T, S, p, A):
    # the same function called twice: two independent sources of uncertainty
    return calc_Ceq(gas, T, S, p) + A * (
        half_abundance_with_mc(gas) + half_abundance_with_mc(gas)
    )


def test_fit_dataframe_with_mc_in_two_calls_of_one_function(monkeypatch):
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
    assert ua_with_two_mc_calls.fast.mc_sites == {"_mc_0": 0.05, "_mc_1": 0.05}

    T_true, A_true = np.array([8.0]), np.array([5e-4])
    data = pd.DataFrame({"S": [10.0], "p": [0.98]})
    for tracer in TRACERS:
        data[tracer] = [ua_with_two_mc_calls.fast(tracer, 8.0, 10.0, 0.98, 5e-4)]

    # share is passed up from the called function with its factors
    assert ua_with_two_mc_calls.fast.mc_share == {
        "_mc_0": ("tracers",),
        "_mc_1": ("tracers",),
    }

    nmc = 2000
    result = TracerModel(ua_with_two_mc_calls).fit_dataframe(
        data, TRACERS, {"T": 15, "A": 5e-4}, do_warnings=False, tqdm_bar=False, nmc=nmc
    )
    A = result.get_results("A")[0]

    # In each draw, A * (factor_1 + factor_2) / 2 = A_true. With independent factors,
    # their mean scatters by 0.05 / sqrt(2) = 0.035; if both calls shared one
    # factor (correlated), it would scatter by 0.05.
    mean_factor = A_true[0] / A
    assert mean_factor.std() == approx(0.05 / np.sqrt(2), abs=0.004)


# what one mc() factor is shared by in each draw: samples and/or tracers


@pytest.mark.parametrize("share", ["both", "t", "s", ()])
def test_fit_dataframe_draws_mc_factors_by_share(share, monkeypatch):
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))

    @unit_aware({"gas": None} | UNITS_IN, "mol_g/kg")
    def ua_with_shared_mc(gas, T, S, p, A):
        return calc_Ceq(gas, T, S, p) + A * mc(0.05, share=share)(abn(gas))

    # exact data and no error columns: only the mc() factors vary between draws
    data = pd.DataFrame({"S": [10.0, 30.0], "p": [0.98, 1.01]})
    for tracer in TRACERS:
        data[tracer] = [
            ua_with_shared_mc.fast(tracer, T, S, p, A)
            for T, S, p, A in zip([8.0, 20.0], data["S"], data["p"], [2e-4, 7e-4])
        ]
    draws = (
        TracerModel(ua_with_shared_mc)
        .fit_dataframe(
            data, TRACERS, {"T": 15, "A": 5e-4}, do_warnings=False, tqdm_bar=False, nmc=20
        )
        .get_draws()
    )
    factors = draws["mc"]
    # without measurement errors, the reduced chi2 is not meaningful
    assert draws["fit", "red. chi2"].isna().all()

    # one column for all tracers, or one per tracer
    shared_by_tracers = share in ("both", "t")
    if shared_by_tracers:
        assert list(factors.columns) == ["_mc_0"]
    else:
        assert list(factors.columns) == [f"_mc_0 {t}" for t in TRACERS]
        assert factors.nunique(axis=1).eq(len(TRACERS)).all()
    # the same factors for both samples, or independent ones
    shared_by_samples = share in ("both", "s")
    assert np.array_equal(factors.loc[0], factors.loc[1]) == shared_by_samples

    # Each fit used the recorded factors, each for its tracer: its chi2 follows from
    # them (relative residuals, as there are no errors)
    for (sample, _), row in draws.iterrows():
        S, p = data.loc[sample, ["S", "p"]]
        modelled = [
            ua_with_shared_mc.fast(
                tracer,
                row["fitted", "T"],
                S,
                p,
                row["fitted", "A"],
                _mc_0=row["mc", "_mc_0" if shared_by_tracers else f"_mc_0 {tracer}"],
            )
            for tracer in TRACERS
        ]
        measured = data.loc[sample, TRACERS].to_numpy(float)
        chi2 = np.sum(((modelled - measured) / measured) ** 2)
        assert row["fit", "chi2"] == approx(chi2, rel=1e-6, abs=1e-20)
