import warnings

import numpy as np
import pytest

from pagos.gas import calc_Ceq, calc_Cstar, calc_dCstar_dS, calc_dCstar_dT, calc_Sc

FUNCTIONS = {
    "Cstar": calc_Cstar,
    "dCstar_dT": calc_dCstar_dT,
    "dCstar_dS": calc_dCstar_dS,
}


@pytest.mark.parametrize("name", FUNCTIONS)
@pytest.mark.parametrize(
    "gas, form", [("He", "vantHoffLin_SQuad"), ("N2", "scaledCubic_SLin")]
)
@pytest.mark.parametrize("ab", [1e-6, np.array([1e-6, 2e-6])])
def test_unused_ab_warns_once_and_is_ignored(name, gas, form, ab):
    func = FUNCTIONS[name]
    with pytest.warns(UserWarning) as caught:
        result = func(gas, 10, 35, ab)
    assert [str(w.message) for w in caught] == [
        f"ab argument is not implemented for __calc_{name}_{form}, ignoring"
    ]
    assert result == func(gas, 10, 35)


@pytest.mark.parametrize("gas, args", [("He", ()), ("N2", ()), ("SF6", (1e-11,))])
def test_no_warning(gas, args):
    # ab not given, or given to a form that uses it
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for func in FUNCTIONS.values():
            func(gas, 10, 35, *args)
        calc_Ceq(gas, 10, 35, 1, *args)


@pytest.mark.parametrize("func", [*FUNCTIONS.values(), calc_Sc])
def test_unknown_gas(func):
    with pytest.raises(NotImplementedError, match="does not know the gas 'Rn'"):
        func("Rn", 10, 35)
