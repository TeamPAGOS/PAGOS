# Non-Multiplicative Quantities
It is possible to run into the issue of non-multiplicative quantities, particularly when dealing with temperature calculations. This is explained well in the [Pint documentation](https://pint.readthedocs.io/en/stable/user/nonmult.html).

PAGOS deals with this by assuming "delta-units" wherever necessary. Consider the following scenario:
```py
from pagos import pQ
sum_temp = pQ(10, 'degC') + pQ(20, 'degC')
```
Should the value of `sum_temp` be:

- (10 + 20) °C = 30 °C?
- (10 °C = 283.15 K) + (20 °C = 293.15 K) = 576.3 K = 303 °C?
- Some other combination?

The answer is ambiguous, so PAGOS will raise an error:
```
>>> sum_temp = pQ(10, 'degC') + pQ(20, 'degC')
pint.errors.OffsetUnitCalculusError: Ambiguous operation with offset unit (degree_Celsius, degree_Celsius). See https://pint.readthedocs.io/en/stable/user/nonmult.html for guidance.
```
When incorporating temperature calculations into models, this needs to be kept in mind. As an example, look at the source code for `calc_vappres`:
```python
@unit_aware({"T": "degC"}, "mbar")
def calc_vappres(T: float) -> float:
    """Calculate water vapour pressure over seawater at given temperature, according to Dyck and Peschke 1995.

    ## Units
        **default units in** — `T`:°C
        **default units out** — mbar

    Args:
        T (float): Temperature

    Returns:
        float: Calculated water vapour pressure
    """
    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    p0, c = DYCK_PESCHKE_95_COEFFS["p0"], DYCK_PESCHKE_95_COEFFS["c"]
    pv = p0 * 10 ** ((7.567 * T) / (T + c))
    return pv
```
The Dycke and Peschke 1995 formula:

$$
p = p_0\cdot10^{\frac{7.567\cdot T}{T+c}}
$$

assumes that $T$ is the value of temperature in °C, but really the formula's units don't make sense: $7.567\cdot T$ is ambiguous, as is its quotient with $T+c$. So either we can interpret $T$ as the dimensionless magnitude of the real temperature in celsius, or as Δ°C (difference in temperature from 283.15 K). We happen to have opted for the latter in the above example.