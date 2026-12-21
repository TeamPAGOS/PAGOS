# Functions
## Gas and Water Calculations
PAGOS supplies a number of functions to calculate properties of water and dissolved gases therein,
in the `water` and `gas` modules. They are summarised below.

| Module     | Function              | Calculates                                                                           | Default units in                                                 | Default units out     |
|------------| ----------------------|--------------------------------------------------------------------------------------|------------------------------------------------------------------|-----------------------|
| `water.py` | `calc_dens`           | Density $\rho(T, S)$ of water                                                        | `T`: °C, `S`: ‰                                                  | kg/m³                 |
|            | `calc_dens_Sderiv`    | $d\rho/ dS$                                                                          | `T`: °C, `S`: ‰                                                  | kg/m³/‰               |
|            | `calc_dens_Tderiv`    | $d\rho/ dT$                                                                          | `T`: °C, `S`: ‰                                                  | kg/m³/K               |
|            | `calc_kinvisc`        | Kinematic viscosity $\nu(T, S)$ of water                                             | `T`: °C, `S`: ‰                                                  | m²/s                  |
|            | `calc_vappres`        | Vapour pressure $p_v(T)$ over water                                                  | `T`: °C                                                          | mbar                  |
|            | `calc_vappres_Tderiv` | $dv_p/ dT$                                                                           | `T`: °C                                                          | mbar/K                |
| `gas.py`   | `calc_Sc`             | Schmidt number $\mathrm{Sc}(T, S)$ of a gas in water                                 | `T`: °C, `S`: ‰                                                  | dimensionless         |
|            | `calc_Ceq`            | Equilibrium concentration $C^\mathrm{eq}(T, S, p)$ of a gas in water                 | `T`: °C, `S`: ‰, `p`: atm, `ab`: mol<sub>g</sub>/mol             | mol<sub>g</sub>/kg    |
|            | `calc_dCeq_dT`        | $dC^\mathrm{eq}/dT$                                                                  | `T`: °C, `S`: ‰, `p`: atm, `ab`: mol<sub>g</sub>/mol             | mol<sub>g</sub>/kg/K  |
|            | `calc_dCeq_dS`        | $dC^\mathrm{eq}/dS$                                                                  | `T`: °C, `S`: ‰, `p`: atm, `ab`: mol<sub>g</sub>/mol             | mol<sub>g</sub>/kg/‰  |
|            | `calc_dCeq_dp`        | $dC^\mathrm{eq}/dp$                                                                  | `T`: °C, `S`: ‰, `p`: atm, `ab`: mol<sub>g</sub>/mol             | mol<sub>g</sub>/kg/atm |
|            | `calc_Cstar`          | Concentration $C^\ast(T, S)$ of a given gas in water at 1 atm moist air pressure     | `T`: °C, `S`: ‰, `ab`: mol<sub>g</sub>/mol                       | mol<sub>g</sub>/kg    |
|            | `calc_dCstar_dT`      | $dC^\ast/dT$                                                                         | `T`: °C, `S`: ‰, `ab`: mol<sub>g</sub>/mol                       | mol<sub>g</sub>/kg/K  |
|            | `calc_dCstar_dS`      | $dC^\ast/dS$                                                                         | `T`: °C, `S`: ‰, `ab`: mol<sub>g</sub>/mol                       | mol<sub>g</sub>/kg/‰  |

PAGOS also provides some getters for gas _properties_:

| Module   | Function             | Calculates                                                  | Units out                         |
|----------|----------------------|-------------------------------------------------------------|-----------------------------------|
| `gas.py` | `abn`                | Abundance of gas in the atmosphere                          | mol<sub>g</sub>/mol               |
|          | `molvol`             | Molar volume of a gas                                       | ccSTP<sub>g</sub>/mol<sub>g</sub> |
|          | `molmass`            | Molar mass of a gas                                         | g<sub>g</sub>/mol<sub>g</sub>     |
|          | `get_ice_frac_coeff` | Gas's partitioning coefficient between ice and water phases | dimensionless                     |

These are the functions that provide the backbone for the builtin gas exchange models in PAGOS. They are all unit-aware, as explained in the next sections.

## Unit-aware
All of the above functions can handle unit-laden inputs (i.e. [`PAGOSQuantity`](Quantities%20and%20Magnitudes.md) objects), and can work just as well without units being specified, where a default set of units is assumed. For example, the following calculations all produce the same result:
```py
from pagos import pQ
from pagos.gas import calc_kinvisc
# default units of degC and permille assumed
nu1 = calc_kinvisc(10, 8)
# units of degC and permille explicitly given
nu2 = calc_kinvisc(pQ(10, 'degC'), pQ(8, 'permille'))
# units of Kelvin and permille explicitly given
nu3 = calc_kinvisc(pQ(283.15, 'K'), pQ(8, 'permille'))
# mixture of default and specified units
nu4 = calc_kinvisc(10, pQ(0.8, 'percent'))               
```

The result of a PAGOS function is also a `PAGOSQuantity`, and its magnitude can be extracted with `.magntiude`.

## Gas-specific functions
There are some functions which have different behaviour depending on the input gas. These are found in `gas.py` and all have `gas` as their first argument (see the tables above). Gases are always passed as strings:
```py
c1 = calc_Ceq(gas="Ne", T=30, S=11, p=0.97) # explicit with keywords
c2 = calc_Ceq("Kr", 30, 11, 0.97) # with no keywords, gas argument must come first
...
```

## Built-in gases
The current available gases in PAGOS are:
- Helium (`"He"`)
- Neon (`"Ne"`)
- Argon (`"Ar"`)
- Krypton (`"Kr"`)
- Xenon (`"Xe"`)
- CFC-12 (`"CFC12"`)
- SF<sub>6</sub> (`"SF6"`)
- N2 (`"N2"`)
- CO<sub>2</sub> (`"CO2"`)

!!! note "Carbon dioxide"
    CO<sub>2</sub> reacts with water, so its concentrations in PAGOS are of dissolved CO<sub>2</sub> (CO<sub>2</sub>(aq) + H<sub>2</sub>CO<sub>3</sub>), not of total dissolved inorganic carbon (DIC).

## Unit-aware functions
All the calculation functions listed above are examples of `unit_aware` functions. The base calculations are written using regular Python syntax and then decorated using the `@unit_aware` decorator. For example, see `calc_dens`'s source code. The actual equation from the literature (Gill 1982) that this function emulates is

$$
\begin{aligned}
\rho_0 &= a_0 + a_1T + a_2T^2 + a_3T^3 + a_4T^4 + a_5T^5,\\
\rho &= \rho_0 + S(b_0 + b_1T + b_2T^2 + b_3T^3 + b_4T^4)\\
     &+ S^{3/2}(c0 +c_1T + c_2T^2)\\
     &+ S^2d_0,
\end{aligned}
$$

where temperatures are in °C and salinity is in permille. There is already a units problem intrinsic to the equation itself: °C has ambiguous arithmetic in these polynomials, e.g. if $T$ is 10 °C, is $T^2$ 100 "°C²" or (283.15 K)² =  80173.9225 K = 79900.7725? Of course the unit of °C² makes no sense and actually the units of the $T$-terms in this equation are Δ°C = "difference in K from 273.15 K". This problem is dealt with in the first line of the Python function:

```py
@unit_aware({"T": "degC", "S": "permille"}, "kg/m^3")
def calc_dens(T: float, S: float) -> float:
    """Calculate density of seawater at a given temperature and salinity, according to Gill 1982.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — kg/m³

    Args:
        T (float): Temperature
        S (float): Salinity

    Returns:
        float: Calculated density
    """

    T = T - pQ(0, "degC")  # °C -> Δ°C from 0 °C, for arithmetic in T (as in Pint)
    a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, c0, c1, c2, d0 = get_G82_coeffs()
    rho0 = a0 + a1 * T + a2 * T**2 + a3 * T**3 + a4 * T**4 + a5 * T**5

    rho = (
        rho0
        + S * (b0 + b1 * T + b2 * T**2 + b3 * T**3 + b4 * T**4)
        + (S ** (3 / 2)) * (c0 + c1 * T + c2 * T**2)
        + d0 * S**2
    )
    return rho
```

Looking at the function, we can analyse all the places units turn up:

```py
T = T - pQ(0, "degC")
```
This is that correction mentioned above, turning an input in °C into Δ°C. 
```py
a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, c0, c1, c2, d0 = get_G82_coeffs()
```
This retrieves the values of the coefficients in the equation, which have units of kg m⁻³, kg m⁻³ K⁻¹, kg m⁻³ K⁻², etc.
```py
rho0 = a0 + a1 * T + a2 * T**2 + a3 * T**3 + a4 * T**4 + a5 * T**5
```
First line of the actual mathematics, calculates the salt-independent $\rho_0$ term, in kg m⁻³.
```py
rho = (
        rho0
        + S * (b0 + b1 * T + b2 * T**2 + b3 * T**3 + b4 * T**4)
        + (S ** (3 / 2)) * (c0 + c1 * T + c2 * T**2)
        + d0 * S**2
    )
```
The rest of the mathematics, including the salt-dependent terms. The result will also be in kg m⁻³.

We can imagine at every one of these steps, if the user had input different units, the result would not be correct: e.g. if `S` were input as percent instead of permille, the salt-dependent terms would be off by a factor of 10/32/100, and if `T` were in K instead of °C, it would be erroneously offset by 273.15 Δ°C. It is for this reason that we wrap the function in `@unit_aware`.
```py
def unit_aware(default_units_in: dict | None, units_out: str | None, debug=False):
    """Decorator for unit-aware functions. The incoming arguments are forcibly
    converted to `default_units_in` and the output is converted to `units_out`.
    """
    ...
```
The `default_units_in` argument does two things:
1. If no units are present in the function arguments, the `default_units_in` are assumed. E.g. literal float `T=10` passed to `calc_dens` -> equivalent to passing `pQ(10, 'degC')`)
2. If units are present and different from `default_units_in`, conversion happens before the function is run. E.g. quantity `T=pQ(283.15, K)` passed to `calc_dens` -> equivalent to passing `pQ(10, 'degC')`.

Similarly, `units_out` converts the output. As it happens, the return value of `calc_dens` is already in kg m⁻³, so the conversion does nothing.

NB: every key of `default_units_in` must be a parameter of the function. A misspelt or renamed key raises a `ValueError`.

We can see the action of the decorator summarised in the following:
```py
>>> calc_dens(4, 25) == calc_dens(pQ(4, "degC"), pQ(25, "permille")) == calc_dens(pQ(277.15, "K"), pQ(2.5, "percent"))
True
```

## `unit_lookup`s
The getters mentioned previously are also unit-aware, but have a slightly different decorator. They do not involve arithmetic and only look up values from internal tables in PAGOS. They are decorated thus:
```py
@unit_lookup("mol_g/mol")
def abn(gas: str):
    return ABUNDANCES[gas]
```
(here, `ABUNDANCES` is one of these internal tables). There is now no `default_units_in` argument, as a lookup cannot be dependent on units. In this case, it is only dependent on the `gas` (string) argument. The only units of importance are the `units_out`. It may seem redundant to do this, as the entries of `ABUNDANCES` all have the same units (up to the gas suffix, so `mol_He/mol`, `mol_Ne/mol`, etc.). The reason is that we must _mark_ getter functions so that they can be parsed for fast calculations. This is explained in [the next section](Fast%20Calculations.md#necessity-of-unit_lookup).