"""Monte Carlo with mc() in the user's own equations, given to add_gas."""

import numpy as np
import pandas as pd
import pytest
from pytest import approx

import pagos.modelling
from pagos import SolubilityForm, add_gas, builtin_models, pQ
from pagos.core import fixmc, mc, unit_aware
from pagos.gas import calc_Ceq, calc_Cstar, calc_dCstar_dS, calc_dCstar_dT, calc_Sc
from pagos.modelling import draw_mc_factors

UNITS = {"gas": None, "T": "degC", "S": "permille"}
TRACERS = ["He", "Ne", "Kr", "Xe"]


@unit_aware(UNITS, "mol_g/kg")
def like_argon(gas, T, S):
    number = calc_Cstar("Ar", T, S) / pQ(1, "mol_Ar/kg")
    return mc(0.02)(number) * pQ(1, f"mol_{gas}/kg")


@unit_aware(UNITS, "mol_g/kg")
def like_argon_grouped(gas, T, S):
    number = calc_Cstar("Ar", T, S) / pQ(1, "mol_Ar/kg")
    return mc(0.02, group="solubility")(number) * pQ(1, f"mol_{gas}/kg")


@unit_aware(UNITS, "mol_g/kg")
def two_terms(gas, T, S):
    number = calc_Cstar("Ar", T, S) / pQ(1, "mol_Ar/kg")
    sum_of_terms = mc(0.02)(number) + mc(0.01)(number * (S / pQ(35, "permille")))
    return sum_of_terms * pQ(1, f"mol_{gas}/kg")


@unit_aware(UNITS, "dimensionless")
def Sc_like_argon(gas, T, S):
    return mc(0.05)(calc_Sc("Ar", T, S))


@pytest.fixture(scope="module", autouse=True)
def gases():
    builtin_models.ua("Ar", 10, 35, 1, 0)  # used before the gases are added
    add_gas("MC1", 39.948, 0.00934, solubility=[like_argon], schmidt=[Sc_like_argon])
    add_gas("MCgroup", 39.948, 0.00934, solubility=[like_argon_grouped])
    add_gas("MC2", 39.948, 0.00934, solubility=[two_terms])


def names(function, gas):
    return list(function.fast.mc_sites_of(gas).errors)


def draw(function, gas, nmc=2000):
    # {name: nmc numbers}, as a fit draws them
    factors = draw_mc_factors(function.fast, ["Ne", gas], nmc, 1)
    return {name: factors[name][:, 0, 1] for name in names(function, gas)}


def test_factors_reach_the_equation():
    for function in (calc_Cstar, calc_Ceq):
        args = (10.0, 35.0, 1.0)[: 2 if function is calc_Cstar else 3]
        assert names(function, "MC1") == ["_mc_0"]
        assert names(function, "Ar") == []
        plain = function.fast("MC1", *args)
        assert function.fast("MC1", *args, _mc_0=1.02) == approx(1.02 * plain)
    plain = calc_Sc.fast("MC1", 10.0, 35.0)
    assert calc_Sc.fast("MC1", 10.0, 35.0, _mc_0=1.05) == approx(1.05 * plain)


def test_normal_mode_has_no_mc_in_added_gases():
    assert calc_Ceq("MC1", 10, 35, 1).magnitude == approx(
        calc_Ceq("Ar", 10, 35, 1).magnitude
    )


@pytest.mark.parametrize("derivative", [calc_dCstar_dT, calc_dCstar_dS])
def test_numerical_derivative_belongs_to_one_curve(derivative):
    plain = derivative.fast("MC1", 10.0, 35.0)
    slopes = derivative.fast("MC1", 10.0, 35.0, **draw(derivative, "MC1"))
    assert np.std(slopes / plain) == approx(0.02, rel=0.1)


def test_numerical_derivative_keeps_the_terms_independent():
    factors = np.array(list(draw(calc_dCstar_dT, "MC2").values()))
    # first and second mc(), at T + STEP_T and at T - STEP_T
    correlation = np.corrcoef(factors)
    assert correlation[0, 2] == approx(1) and correlation[1, 3] == approx(1)
    assert abs(correlation[0, 1]) < 0.1


def test_calls_in_a_model_are_independent_without_a_group():
    # qs_dwarf uses the solubility at T and T_m, and the derivative at T_m
    factors = np.array(list(draw(builtin_models.qs_dwarf, "MC1").values()))
    correlation = np.corrcoef(factors)
    assert len(factors) == 5  # Ceq, Ceq, and C* and two points of the slope
    assert np.all(np.abs(correlation[0, 1:]) < 0.1)
    assert correlation[3, 4] == approx(1)


def test_calls_in_a_model_vary_together_with_a_group():
    factors = np.array(list(draw(builtin_models.qs_dwarf, "MCgroup").values()))
    assert len(factors) == 5
    assert factors == approx(np.tile(factors[0], (5, 1)))


def test_other_tracers_do_not_vary():
    factors = draw_mc_factors(calc_Ceq.fast, ["Ne", "MC1"], 100, 1)
    assert np.all(factors["_mc_0"][:, :, 0] == 1)
    assert np.std(factors["_mc_0"][:, :, 1]) > 0


def test_group_scales_with_the_relative_error():
    @unit_aware({"gas": None, "a": "m", "b": "m"}, "m")
    def grouped(gas, a, b):
        return mc(0.02, group=1)(a) + mc(0.1, group=1)(b) + mc(0.1, group=2)(b)

    first, second, other = draw(grouped, "MC1").values()
    assert (second - 1) / 0.1 == approx((first - 1) / 0.02)
    assert abs(np.corrcoef(first, other)[0, 1]) < 0.1


def test_group_with_different_shares_raises():
    @unit_aware({"gas": None, "a": "m"}, "m")
    def mixed(gas, a):
        return mc(0.02, group="x")(a) + mc(0.02, group="x", share=())(a)

    with pytest.raises(ValueError, match="group 'x' have different values of share"):
        draw(mixed, "MC1")


def test_group_that_is_not_a_name_raises():
    with pytest.raises(ValueError, match="must be a name or a whole number"):

        @unit_aware({"a": "m"}, "m")
        def bad_group(a):
            return mc(0.02, group=["x"])(a)


def test_fixmc_blocks_the_equation():
    @unit_aware(UNITS | {"p": "atm"}, "mol_g/kg")
    def fixed(gas, T, S, p):
        return fixmc(0.01)(calc_Ceq(gas, T, S, p))

    assert fixed.fast.mc_sites_of("MC1").errors == {"_mc_0": 0.01}


def test_own_mc_keeps_its_name_for_every_gas():
    @unit_aware(UNITS | {"p": "atm"}, "mol_g/kg")
    def model(gas, T, S, p):
        return calc_Ceq(gas, T, S, p) * mc(0.03)(1)

    assert model.fast.mc_sites_of("Ne").errors == {"_mc_0": 0.03}
    assert model.fast.mc_sites_of("MC1").errors == {"_mc_1": 0.02, "_mc_0": 0.03}


def test_function_without_gas():
    @unit_aware({"T": "degC"}, "mol_MC1/kg")
    def at_35(T):
        return calc_Cstar("MC1", T, pQ(35, "permille"))

    assert at_35.fast.mc_sites == {"_mc_0": 0.02}
    assert at_35.fast(10.0, _mc_0=1.02) == approx(1.02 * at_35.fast(10.0))


def test_loop_over_gases_warns():
    with pytest.warns(UserWarning, match="ignores the mc.* in the equations of .*MC1"):

        @unit_aware({"T": "degC", "S": "permille"}, "dimensionless")
        def sum_of_Sc(T, S):
            total = 0
            for g in ("Ne", "MC1"):
                total = total + calc_Sc(g, T, S)
            return total


def test_adding_again_with_another_mc_raises():
    @unit_aware(UNITS, "mol_g/kg")
    def like_argon(gas, T, S):
        number = calc_Cstar("Ar", T, S) / pQ(1, "mol_Ar/kg")
        return mc(0.03)(number) * pQ(1, f"mol_{gas}/kg")

    with pytest.raises(ValueError, match="already has a gas 'MC1' with other data"):
        add_gas(
            "MC1", 39.948, 0.00934, solubility=[like_argon], schmidt=[Sc_like_argon]
        )


def test_analytic_derivative_varies_with_its_equation_in_a_group():
    @unit_aware(UNITS, "mol_g/kg/K")
    def slope(gas, T, S):
        number = calc_dCstar_dT("Ar", T, S) / pQ(1, "mol_Ar/kg/K")
        return mc(0.02, group="solubility")(number) * pQ(1, f"mol_{gas}/kg/K")

    form = SolubilityForm(like_argon_grouped, dCstar_dT=slope)
    add_gas("MCslope", 39.948, 0.00934, solubility=[form])
    factors = np.array(list(draw(builtin_models.qs_dwarf, "MCslope").values()))
    assert factors == approx(np.tile(factors[0], (len(factors), 1)))
    assert names(calc_dCstar_dT, "MCslope") == ["_mc_0"]


def test_fit_with_mc_in_an_equation(monkeypatch, capsys):
    monkeypatch.setattr(pagos.modelling, "rng", np.random.default_rng(0))
    tracers = [*TRACERS, "MC1"]
    row = {t: builtin_models.ua.fast(t, 12.0, 5.0, 1.0, 3e-3) for t in tracers}
    row |= {f"{t} err": 0.01 * row[t] for t in tracers}
    data = pd.DataFrame([row | {"S": 5, "p": 1, "S err": 0, "p err": 0}] * 2)
    result = builtin_models.ua_model.fit_dataframe(
        data, tracers, {"T": 10, "A": 1e-3}, do_warnings=False, tqdm_bar=False, nmc=200
    )
    drawn = result.draws["mc"]
    assert list(drawn.columns) == ["_mc_0 MC1"]
    assert drawn["_mc_0 MC1"].std() == approx(0.02, rel=0.2)
    assert "mc(0.02)(num...)" in result.summary
    assert result.draws["fitted", "T"].mean() == approx(12, abs=0.3)
