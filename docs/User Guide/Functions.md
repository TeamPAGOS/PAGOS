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

The result of a PAGOS function is also a `PAGOSQuantity`, and its magnitude can be extracted with `.magnitude`.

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
- CFC-11 (`"CFC11"`)
- CFC-12 (`"CFC12"`)
- SF<sub>6</sub> (`"SF6"`)
- N<sub>2</sub> (`"N2"`)
- CO<sub>2</sub> (`"CO2"`)

You can also [add your own gases](#adding-a-gas).

!!! note "Carbon dioxide"
    CO<sub>2</sub> reacts with water, so its concentrations in PAGOS are of dissolved CO<sub>2</sub> (CO<sub>2</sub>(aq) + H<sub>2</sub>CO<sub>3</sub>), not of total dissolved inorganic carbon (DIC).

!!! note "Ice fractionation"
    PAGOS has no ice fractionation coefficient for N<sub>2</sub> and CO<sub>2</sub>, so the models with ice (`taylor_swif`, `taylor_swift`, `dwarf` and `qs_dwarf`) raise a `NotImplementedError` for these gases.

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
2. If units are present and different from `default_units_in`, conversion happens before the function is run. E.g. quantity `T=pQ(283.15, 'K')` passed to `calc_dens` -> equivalent to passing `pQ(10, 'degC')`.

Similarly, `units_out` converts the output. As it happens, the return value of `calc_dens` is already in kg m⁻³, so the conversion does nothing.

NB: every key of `default_units_in` must be a parameter of the function. A misspelt or renamed key raises a `ValueError`.

For functions of a gas, `default_units_in` also contains `"gas": None`, as the name of a gas has no units. The units of the result can then be written with the general `mol_g`, which PAGOS replaces with the units of the gas, e.g. `mol_He`.

We can see the action of the decorator summarised in the following:
```py
>>> calc_dens(4, 25) == calc_dens(pQ(4, "degC"), pQ(25, "permille")) == calc_dens(pQ(277.15, "K"), pQ(2.5, "percent"))
True
```

## `unit_lookup`s
The getters mentioned previously are also unit-aware, but have a slightly different decorator. They do not involve arithmetic and only look up values that are stored in PAGOS. They are decorated thus:
```py
@unit_lookup("mol_g/mol")
def abn(gas: str):
    return GASES[gas].abundance
```
(see [below](#gas-data-and-sources) for `GASES`). There is now no `default_units_in` argument, as a lookup cannot be dependent on units. In this case, it is only dependent on the `gas` (string) argument. The only units of importance are the `units_out`. It may seem redundant to do this, as the abundances all have the same units (up to the gas suffix, so `mol_He/mol`, `mol_Ne/mol`, etc.). The reason is that we must _mark_ getter functions so that they can be parsed for fast calculations. This is explained in [Fast Calculations](Fast%20Calculations.md#necessity-of-unit_lookup).

## Gas data and sources
The data PAGOS has for each gas, and where they come from, are in `GASES`:
```py
>>> from pagos import GASES
>>> list(GASES)
['He', 'Ne', 'Ar', 'Kr', 'Xe', 'CFC11', 'CFC12', 'SF6', 'N2', 'CO2']
>>> Ar = GASES["Ar"]
>>> print(Ar.molar_mass)
39.948 gram_Ar / mole_Ar
>>> Ar.sources
{'solubility': ['Jenkins et al. 2019', 'Hamme & Emerson 2004'], 'schmidt': ['Jähne et al. 1987', 'Wanninkhof 1992'], 'ice_fractionation': ['Loose et al. 2023']}
```

Each gas has the following attributes:

| Attribute | Contains |
|-----------|----------|
| `name` | Name of the gas, as passed to the functions above |
| `molar_mass`, `molar_volume`, `abundance` | Same as `molmass`, `molvol` and `abn` |
| `solubility` | Methods for calculating $C^\ast$ |
| `schmidt` | Methods for calculating $\mathrm{Sc}$ |
| `ice_fractionation` | Values of the partitioning coefficient between ice and water (empty if PAGOS has none) |
| `sources` | Sources of all of the above methods and values |

There can be several published methods or values for the same property, so `solubility`, `schmidt` and `ice_fractionation` are sequences. **PAGOS always uses the first one**; any others are there for reference. Each method has the name of its equation (`form`), the coefficients (`coeffs`), their `source`, and sometimes a `note`:
```py
>>> for method in Ar.schmidt:
...     print(method.form, "-", method.source)
eyring - Jähne et al. 1987
cubic_T - Wanninkhof 1992
>>> Ar.schmidt[0].note
"interpolated from He, Ne, Kr and Xe (D against 1/√molar mass), as in R. Hamme's gas_diffusion.m"
```
The ice fractionation coefficient is a single number, so it has a `value` instead of an equation and coefficients:
```py
>>> print(Ar.ice_fractionation[0].value)
0.49 dimensionless
>>> Ar.ice_fractionation[0].source
'Loose et al. 2023'
```

`GASES` is only for looking things up: its gases cannot be changed (but you can [add a gas](#adding-a-gas)), and functions take the name of the gas (`"Ar"`), not the object.

### Adding a gas
You can add a gas that PAGOS does not have with `add_gas`. If its solubility and Schmidt number are calculated with one of the [equations](#equations) below, you only need the coefficients (for other equations, see [Adding a gas with your own equation](#adding-a-gas-with-your-own-equation)). For example, for N<sub>2</sub>O:
```py
>>> from pagos import CalcMethod, add_gas
>>> N2O = add_gas(
...     name="N2O",
...     molar_mass=44.013,     # g/mol
...     abundance=335e-9,      # mol/mol
...     molar_volume=22252,    # ccSTP/mol
...     solubility=[
...         CalcMethod(
...             form="vantHoffQuad_SLin",
...             coeffs={
...                 "a1": -168.2459, "a2": 226.0894, "a3": 93.2817, "a4": -1.48693,
...                 "b1": -0.060361, "b2": 0.033765, "b3": -0.0051862,
...             },
...             source="Weiss & Price 1980",
...         )
...     ],
...     schmidt=[
...         CalcMethod(
...             form="cubic_T",
...             coeffs={"A": 2055.6, "B": 137.11, "C": 4.3173, "D": 0.054350},
...             source="Wanninkhof 1992",
...         )
...     ],
... )
```
N<sub>2</sub>O now works like any other gas, in units, functions and models:
```py
>>> from pagos.gas import calc_Ceq
>>> print(f"{calc_Ceq('N2O', 10, 35, 1).to('nmol_N2O/kg'):.2f}")
10.61 nanomole_N2O / kilogram
```

**Things to consider when adding a gas:**

- **Units of the coefficients**: give plain numbers that fit the units under [Equations](#equations). PAGOS cannot tell if they are for other units. The solubility must be **per kg** of water (papers often will give solubility coefficients per *litre*).
- **Molar volume**: if you leave out `molar_volume`, PAGOS uses that of an ideal gas, 22414 ccSTP/mol. This only affects `ccSTP` units and `molvol`.
- **Every script needs its own `add_gas`**: the gas is gone when Python stops.
- **Data cannot be changed later**: running the same `add_gas` again, e.g. in a notebook cell, is fine. With other data, or a changed function, it raises an error. To correct a mistake, restart Python (or the notebook kernel).
- **Optional data**: `solubility`, `schmidt` and `ice_fractionation` can be left out. Only the functions that need them then raise an error for this gas. Ice fractionation is given as e.g. `[Constant(0.5, "my source")]`, with `from pagos import Constant`.

### Adding a gas with your own equation
If the solubility or the Schmidt number is calculated with an equation that PAGOS does not have, write it as a function and give that to `add_gas` instead of a `CalcMethod`. For example, for O<sub>2</sub>, the solubility of Garcia & Gordon 1992 is a new equation, but the Schmidt number uses `eyring`:
```py
>>> import numpy as np
>>> from pagos import CalcMethod, add_gas, pQ
>>> from pagos.core import unit_aware
>>> @unit_aware({"gas": None, "T": "degC", "S": "permille"}, "mol_g/kg")
... def garcia_gordon(gas, T, S):
...     """Garcia & Gordon 1992"""
...     t = T - pQ(0, "degC")
...     Ts = np.log((pQ(298.15, "delta_degC") - t) / T.to("K"))
...     s = S / pQ(1, "permille")
...     lnC = (
...         5.80871 + 3.20291 * Ts + 4.17887 * Ts**2 + 5.10006 * Ts**3
...         - 9.86643e-2 * Ts**4 + 3.80369 * Ts**5
...         + s * (-7.01577e-3 - 7.70028e-3 * Ts - 1.13864e-2 * Ts**2 - 9.51519e-3 * Ts**3)
...         - 2.75915e-7 * s**2
...     )
...     return np.exp(lnC) * pQ(1e-6, "mol_O2/kg")
>>> O2 = add_gas(
...     name="O2",
...     molar_mass=31.998,
...     abundance=0.2095,
...     solubility=[garcia_gordon],
...     schmidt=[CalcMethod("eyring", {"A": 0.04286, "Ea": 18.70}, "Ferrell & Himmelblau 1967")],
... )
>>> print(f"{calc_Ceq('O2', 10, 35, 1).to('umol_O2/kg'):.2f}")
274.61 micromole_O2 / kilogram
```

**Things to consider when using your own equation:**

- **The function** must take the gas, the temperature and the salinity, in that order, and the first must be called `gas`. It also needs the `@unit_aware` line, which gives the units of the temperature, the salinity and the result (see [Unit-aware functions](#unit-aware-functions)). In that line, write the units of the result with the general `mol_g`: `mol_O2` does not exist until `add_gas` has run. Inside the function, use the units of the gas, e.g. `mol_O2`, or `f"mol_{gas}/kg"` if several gases share the function.
- **Solubility**: the function should return $C^\ast$, the concentration in equilibrium with 1 atm of moist air, per kg of water. PAGOS corrects for other pressures.
- **Schmidt number**: the function should return a `"dimensionless"` number.
- **Check your function**: `add_gas` only checks that it runs and returns the right units, not that the numbers are sensible. Compare it with a value from the paper, as with the 274.61 µmol/kg above.
- **Source**: PAGOS stores the docstring of the function as the source, e.g. in `O2.sources`. Without a docstring, the source is `None`.
- **Derivatives**: `calc_dCeq_dT`, `calc_dCeq_dS` and the `qs_dwarf` model need the derivatives of $C^\ast$. PAGOS calculates them numerically. To use analytic derivatives instead, write them as functions of `gas, T, S` too, in `mol_g/kg/K` and `mol_g/kg/permille`, and give `add_gas` a `SolubilityForm` (`from pagos import SolubilityForm`). You can leave out either of the two:
    ```py
    solubility=[SolubilityForm(garcia_gordon, dCstar_dT=my_dT, dCstar_dS=my_dS)]
    ```
    PAGOS does not check that they match your equation.
- **Monte Carlo**: `mc()` does not work inside these functions, and `add_gas` raises an error if you use it there. Use it in your model instead.

### Equations
Here is a list of equations used in PAGOS for calculating solubility and Schmidt numbers. Solubilities are given as $C^\ast$, the concentration of solute in water in equilibrium with 1 atm of moist air, in mol/kg. This form is common in the literature, and if you wish to implement an existing literature solubility, it must also be in this form of $C^\ast$, with dimensions of [amount gas]/[mass]. This is because further functions such as `calc_Ceq` will depend on this particular form of $C^\ast$ to perform their calculations. If a literature source gives something different (e.g. in mol/L, also common), then simply provide the conversion inside your solubility function.

!!! note "Conversion vs. &quot;conversion&quot;"
    PAGOS does as much as possible to make conversion extremely simple with the `.to()` method. For the above example of converting `mol_g/L` to `mol_g/kg`, this will not work with `.to("mol_g/kg")`, because `kg` of water are incommensurable with `L` of water (unlike with the gases in PAGOS, where `ccSTP_g` is specially implemented to be compatible with `g_g`). This is one of the (hopefully rare) occasions where you have to make sure the unit conversions have been done properly, and incorrect conversions may not get caught by PAGOS. The example above simply requires division by `calc_dens(...)`, so should be relatively straightforward.

In the following, $T$ is the temperature in K, $t$ is the temperature in °C, $S$ is the salinity in ‰ and $\tau = T/(100\ \mathrm{K})$. The remaining symbols are the coefficients in `coeffs`.

For the solubility $C^\ast$:

- `vantHoffLin_SQuad` (used for He, Ne, Ar, Kr, Xe):

    $$C^\ast = \exp\left[A_0 + \frac{A_R}{\tau} + A_L\ln\tau + A_1\tau + S(B_0 + B_1\tau + B_2\tau^2) + C_0S^2\right]$$

- `vantHoffQuad_SLin` (used for CFC-11, CFC-12, SF<sub>6</sub>, CO<sub>2</sub>), where $z$ is the atmospheric abundance of the gas:

    $$C^\ast = z\exp\left[a_1 + \frac{a_2}{\tau} + a_3\ln\tau + a_4\tau^2 + S(b_1 + b_2\tau + b_3\tau^2)\right]$$

- `scaledCubic_SLin` (used for N<sub>2</sub>), where $T_s = \ln\left[(298.15 - t)/T\right]$:

    $$C^\ast = 10^{-6}\exp\left[A_0 + A_1T_s + A_2T_s^2 + A_3T_s^3 + S(B_0 + B_1T_s + B_2T_s^2)\right]$$

For the Schmidt number $\mathrm{Sc}$:

- `eyring` (used for He, Ne, Ar, Kr, Xe, N<sub>2</sub>), where $\nu$ is the kinematic viscosity of the water and $R$ is the molar gas constant:

    $$\mathrm{Sc} = \frac{\nu}{D},\quad D = A\exp\left(-\frac{E_a}{RT}\right)\left(1 - 0.049\frac{S}{35.5}\right)$$

    $A$ (`A`) must be in cm<sup>2</sup>/s and $E_a$ (`Ea`) in kJ/mol.

- `cubic_T` (used for CFC-11, CFC-12, SF<sub>6</sub>, CO<sub>2</sub>), where $f$ is the seawater correction of Wanninkhof 1992:

    $$\mathrm{Sc} = f\cdot(A - Bt + Ct^2 - Dt^3)$$

    $$f = \begin{cases} 1 & S \le 5\ \mathrm{‰} \\[1ex] \dfrac{f_0 + f_1t + f_2t^2 + f_3t^3}{0.94} & S > 5\ \mathrm{‰} \end{cases}$$

    with $f_{0,1,2,3} = 1.052,\ 1.3\times10^{-3},\ 5\times10^{-6},\ -5\times10^{-7}$.

!!! note "The `ab` argument"
    Only `vantHoffQuad_SLin` depends on the atmospheric abundance. For gases that use another equation, including your own, `ab` is ignored, with a warning.
