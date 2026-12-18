"""
Sums and differences of temperatures follow Pint's rules: ambiguous sums with
offset units (e.g. 3 °C + 3 °C) raise an error, and a difference of temperatures
(3 °C - 2 °C) is a temperature difference (1 Δ°C).
"""

import pint
import pytest
from pytest import approx

from pagos.core import unit_aware, ureg


@pytest.mark.parametrize(
    "units_a, units_b",
    [("K", "degC"), ("degC", "K"), ("degC", "degC"), ("degC", "mK"), ("mK", "degC")],
)
def test_ambiguous_sums_of_temperatures_raise(units_a, units_b):
    with pytest.raises(pint.OffsetUnitCalculusError):

        @unit_aware({"a": units_a, "b": units_b}, "K")
        def add(a, b):
            return a + b


def test_temperature_plus_temperature_difference_as_in_pint():
    @unit_aware({"a": "degC", "b": "delta_degC"}, "degC")
    def add(a, b):
        return a + b

    # 3 °C + 2 Δ°C = 5 °C
    assert add.fast(3, 2) == approx(5)


@pytest.mark.parametrize(
    "units_a, units_b, units_out",
    [
        ("delta_degC", "degC", "degC"),  # 3 Δ°C - 2 °C = 1 °C
        ("degC", "degC", "delta_degC"),  # 3 °C - 2 °C = 1 Δ°C
        ("degC", "K", "delta_degC"),  # 3 °C - 2 K = 274.15 Δ°C
        ("K", "degC", "K"),  # 3 K - 2 °C = -272.15 K
    ],
)
def test_differences_of_temperatures_as_in_pint(units_a, units_b, units_out):
    @unit_aware({"a": units_a, "b": units_b}, units_out)
    def subtract(a, b):
        return a - b

    expected = (ureg.Quantity(3, units_a) - ureg.Quantity(2, units_b)).to(units_out)
    assert subtract.fast(3, 2) == approx(expected.magnitude)
