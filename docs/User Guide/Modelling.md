# Modelling
The real power of PAGOS is in its gas exchange modelling capabilities. PAGOS allows for easy user-definition of gas exchange models.

## Writing your own functions
 Say we wanted to implement a simple unfractionated excess air (UA) model (that is, equilibrium concentration $C^\mathrm{eq}$ "topped up" with an excess air component):

$$
C_\mathrm{gas}^\mathrm{UA}(T, S, p, A) = C_\mathrm{gas}^\mathrm{eq}(T, S, p) + A\cdot z,
$$

where $A$ is in the units of $C^\mathrm{eq}_\mathrm{gas}$ and $z$ is the atmospheric abundance of the gas. We could implement it very simply like this:
```py
from pagos.gas import calc_Ceq, abn
from pagos.modelling import TracerModel
def ua_func(gas, T, S, p, A):
    Ceq = calc_Ceq(gas, T, S, p) # -> mol_gas / kg
    z = abn(gas) # -> mol_gas / mol
    return Ceq + A * z
```
Because `calc_Ceq` and `abn` have their own default output units, PAGOS will throw an error if the units of `A` are not compatible:
```
>>> ua_func('Ar', 10, 0, 1, 1e-5)
...
pint.errors.DimensionalityError: Cannot convert from 'mole_Ar / mole' ([amount_Ar] / [substance]) to 'mole_Ar / kilogram' ([amount_Ar] / [mass])
```
A `DimensionalityError` was thrown here because:
- `A` was passed as a float, and is thus _dimensionless_,
- `A * z` therefore evaluates to a quantity with units of $[A]\times[z]=[z]=\mathrm{mol_{Ar}/mol}$,
- but `Ceq` has units of $\mathrm{mol_{Ar}/kg}$,
- the $\mathrm{kg}$ and $\mathrm{mol}$ in the denominators of the units are incommensurable!

Rightfully, the user is refused this calculation. The user could get around this by always passing `A` with units compatible with `mol/kg`:
```py
correct1 = ua_func('Ar', 10, 0, 1, pQ(1e-5, 'mol/kg'))
print(correct1)
# -> 1.74364437e-05 mole_Ar / kilogram
correct2 = ua_func('Ar', 10, 0, 1, pQ(0.01, 'umol/g'))
print(correct2)
# -> 1.74364437e-05 mole_Ar / kilogram
```
However, this is quite tedious, both to type every time, and to remember! Instead, the user can wrap the function just once, and all calls to the function will thenceforth handle units automatically. This is detailed in the next section.
## Automatic unit handling
### `@unit_aware`
Just as PAGOS provides its own functions with default units in and out, you can also decorate your own functions with `@unit_aware`. This is passed as a dictionary of argument-default unit pairs, and one argument for the units out. Note that if the function is gas-dependent, the generic `_g` suffix can be used to substitute for gas-specific units.
```py
from pagos.core import unit_aware

@unit_aware(default_units_in={'gas':None, 'T':'degC', 'S':'permille', 'p':'atm', 'A':'mol/kg'}, units_out='mol_g/kg')
def ua_func(gas, T, S, p, A):
    Ceq = calc_Ceq(gas, T, S, p) # -> mol_gas / kg
    z = abn(gas) # -> mol_gas / mol
    return Ceq + A * z

print(ua_func('Ar', 10, 0, 1, 1e-5))
# -> 1.74364437e-05 mole_Ar / kilogram
```
The arguments to `ua_func` must all be accounted for (including `gas`: it is the name of a gas, not a quantity, so PAGOS should leave it alone, which is what `None` means.) Note that the `units_out` argument has `_g` as a suffix, which is a _generic_ gas signifier (we may not just be interested in Ar, but any number of gases, and we don't want to write a separate function for each one.)

With this, we can use our newly defined function as we do the built-ins from the `gas` or `water` modules:
```py
# works with all literals, based on default_units_in
print(ua_func('Ar', 10, 0, 1, 1e-5))
# works with PAGOSQuantity arguments
print(ua_func('He', pQ(10, 'degC'), pQ(0, 'g/kg'), pQ(1, 'atm'), pQ(1e-5, 'mol/kg')))
# works with mixture of arguments
print(ua_func('CFC-12', 10, 0, 1, pQ(0.01, 'umol/g')))
```

### `None` vs. `"dimensionless"/""`
It is important to note the difference between `None` and `"dimensionless"` or simply an empty unit string `""`. `None` means that the object passed to the function, whether a `PAGOSQuantity` or regular literal, will have its units (or lack thereof) _ignored_. `"dimensionless"`/`""`, on the other hand, will convert the argument into a `PAGOSQuantity` with the units `"dimensionless"`. See the following examples:

/// html | div[style='float: left; width: 48%;']
```py
from pagos.core import unit_aware, pQ

# None as units: means "ignore whatever units are passed in, let them through if they are present."
@unit_aware({'gas':None, 'A':None}, None)
def f(gas, A):
    return A

print(f('Ar', 0.2))
# -> 0.2
print(f('Ar', pQ(0.2, 'dimensionless')))
# -> 0.2 dimensionless
print(f('Ar', pQ(20, 'percent')))
# -> 20 percent

# "dimensionless" as units: means "convert units into dimensionless."
@unit_aware({'gas':None, 'A':'dimensionless'}, None)
def g(gas, A):
    return A

print(g('Ar', 0.2))
# -> 0.2 dimensionless
print(g('Ar', pQ(0.2, 'dimensionless')))
# -> 0.2 dimensionless
print(g('Ar', pQ(20, 'percent')))
# -> 0.2 dimensionless
```
///
/// html | div[style='float: right; width: 48%;']
```py
@unit_aware({'gas':None, 'A':None}, 'dimensionless')
def h(gas, A):
    return A

print(h('Ar', 0.2))
# -> pagos.exceptions.PAGOSUnitError: the result of h is a plain number, so it
#    cannot be converted to 'dimensionless'
# Fails because the return value was never turned into a Quantity ('A':None),
# but the units_out argument means that PAGOS attempts to convert it into
# dimensionless, and a plain number has no units to convert from!
print(h('Ar', pQ(0.2, 'dimensionless')))
# -> 0.2 dimensionless
print(h('Ar', pQ(20, 'percent')))
# -> 0.2 dimensionless

@unit_aware({'gas':None, 'A':'dimensionless'}, 'dimensionless')
def i(gas, A):
    return A

print(i('Ar', 0.2))
# -> 0.2 dimensionless
print(i('Ar', pQ(0.2, 'dimensionless')))
# -> 0.2 dimensionless
print(i('Ar', pQ(20, 'percent')))
# -> 0.2 dimensionless
```
///

/// html | div[style='clear: both;']
///

## `TracerModel` objects
This is all well and good, but in the end we want to optimise our models. Such functionality is packaged in the `modelling` module and its `TracerModel` object.

```py
from pagos.modelling import TracerModel
uaModel = TracerModel(ua_func)
```

When we crate a `TracerModel` in this way, the `default_units_in` and `units_out` are inherited from the wrapped `unit_aware` function. If we had not done this in preparation, we can handle it directly in the constructor:

```py
def ua_func(gas, T, S, p, A):
    Ceq = calc_Ceq(gas, T, S, p) # -> mol_gas / kg
    z = abn(gas) # -> mol_gas / mol
    return Ceq + A * z

uaModel = TracerModel(ua_func, 
                      default_units_in={'gas':None, 'T':'degC', 'S':'permille', 'p':'atm', 'A':'mol/kg'}, 
                      default_units_out='mol_g/kg')
```

The function that the `TracerModel` was constructed with can be accessed with `run` and the argument structure of the supplied function:
```
>>> uaModel.run('Ar', 10, 0, 1, 1e-5)
<PAGOSQuantity(1.74364437e-05, 'mole_Ar / kilogram')>
```
## Fitting models
To fit the created `TracerModel`, we need to supply it with data. For now, let us imagine we have one sample in which we measured the following noble gas concentrations, salinity and atmospheric pressure:

$$
\begin{aligned}
\mathrm{He} &= (2.93\, \pm\, 0.02) \times10^{-9}\, \mathrm{mol/kg}\\
\mathrm{Ne} &= (1.16\, \pm\, 0.01) \times10^{-8}\, \mathrm{mol/kg}\\
\mathrm{Ar} &= (1.67\, \pm\, 0.01) \times10^{-5}\, \mathrm{mol/kg}\\
\mathrm{Kr} &= (3.68\, \pm\, 0.02) \times10^{-9}\, \mathrm{mol/kg}\\
\mathrm{Xe} &= (5.08\, \pm\, 0.06) \times10^{-10}\, \mathrm{mol/kg}\\
S &= 23.4\, \mathrm{g/kg}\\
p &= 1.00\, \mathrm{atm}
\end{aligned}
$$

We can use the `fit` method of `TracerModel` to find the set of remaining model parameters (in this case `A` and `T`) which best reproduce our measurements:
```py
import numpy as np

fixed = {"S":23, "p":1}
init_guesses = {"T":10, "A":0}
noblegases = ['He', 'Ne', 'Ar', 'Kr', 'Xe']
obs_NGs = np.array([2.93e-9, 1.16e-8, 1.67e-5, 3.68e-9, 5.08e-10])
err_NGs = np.array([2e-11, 1e-10, 1e-7, 2e-11, 6e-12])

fit = uaModel.fit(fixed_regressors=fixed,
                  regressors_to_fit=init_guesses, 
                  tracers=noblegases,
                  obs_tr=obs_NGs, 
                  obs_tr_errs=err_NGs)
```
Calling `TracerModel.fit(...)` prints a summary automatically, including the reduced χ² statistic and fitted values with standard deviations. Note that the errors on the fitted parameters are estimated from the Jacobian matrix generated in the Levenberg-Marquardt algorithm, and for very exotic minimisation problems they may not be very accurate. We will come back to this later when we look at [Monte Carlo fitting](#investigating-with-monte-carlo-fitting).
The correlations between fitted parameters are also shown.
```
Fit summary: ua_func, fitted T, A
Fit succeeded. (10 model evaluations)
red. χ² = 0.57 (3 degrees of freedom)

Results (value ± standard error):
  T [°C]      10.14 ± 0.17
  A [mol/kg]  (2.049 ± 0.032)e-4

Correlation between fitted parameters (from the covariance matrix):
  T - A: 0.38
```

The result is a `MinimizerResult` object from [LMFIT](https://lmfit.github.io/lmfit-py/). The fitted values can be accessed via the `params` attribute, and can be nicely displayed thus:
```
>>> fit.params.pretty_print()
Name     Value   Min   Max    Stderr    Vary    Expr    Brute_Step
A    0.0002049  -inf   inf 3.201e-06    True    None          None
S           23  -inf   inf         0   False    None          None
T        10.14  -inf   inf    0.1677    True    None          None
p            1  -inf   inf         0   False    None          None
```

## Fitting models to `DataFrame`
Normally, you will have more than just one sample to fit, usually in the form of a table. `TracerModel`s can read [pandas](https://pandas.pydata.org/) `DataFrame` objects and fit all the rows using the `fit_dataframe` method.

Let's say we have the following data:

```
>>> import pandas as pd
>>> measdata = pd.read_csv('path/to/your/data')
>>> measdata.head()
           S            p p unit  ...        Kr err            Xe        Xe err
0  28.948283  1024.466872   mbar  ...  3.142177e-11  2.944933e-10  2.435486e-12
1  16.287310  1011.725550   mbar  ...  3.062796e-11  3.607841e-10  3.178305e-12
2  33.624105  1011.753259   mbar  ...  4.407964e-11  4.305300e-10  4.705975e-12
3  32.784463   992.085855   mbar  ...  3.400173e-11  2.882416e-10  1.587661e-12
4  31.509290   989.647190   mbar  ...  2.627766e-11  3.985973e-10  2.320222e-12

[5 rows x 13 columns]
```

Each tracer has a column for its values and an `err` column for their errors. Note the `p unit` column: the pressures are given in mbar, not in the model's default units of atm.

!!! note "Formatting"
    PAGOS includes a relatively powerful parser to automatically detect measurement errors and units. The name of the tracer/regressor must be identical in the error or units column (`S` and `S err` will parse, but `S` and `Salinity err` will not). The recognised error indicators are `err`, `errs`, `error`, `errors`, `uncertainty`, `uncertainties`, `sigma`, `sigmas`, `err.`, `err.s`, `Err`, `Errs`, `Error`, `Errors`, `Uncertainty`, `Uncertainties`, `Sigma`, `Sigmas`, `Err.`, `Err.s` and can be placed (with a space) before or after the tracer/regressor name. The recognised unit indicators are `unit`, `units`, `dim`, `dims`, `dimension`, `dimensions`, `dim.`, `dim.s`, `Unit`, `Units`, `Dim`, `Dims`, `Dimension`, `Dimensions`, `Dim.`, `Dim.s`.

    NB: parameter names to the function should not have names that clash with these indicators, e.g. a parameter for potential density called `"sigma"`.

To fit all the samples (rows) with our UA model in one command, we use `fit_dataframe`, with much the same structure as `fit`. The fixed regressors (`S` and `p`) are taken from the columns of the `DataFrame`:

```py
init_guesses = {"T":10, "A":0}
noblegases = ['He', 'Ne', 'Ar', 'Kr', 'Xe']

fitdf = uaModel.fit_dataframe(data=measdata,
                              regressors_to_fit=init_guesses,
                              tracers=noblegases)
```
This produces the following output:
```
FIT WARNING: No columns found for the unit on He, Ne, Ar, Kr and Xe, assuming the default units of the function return (mol_gas/kg).
FIT WARNING: No columns found for the unit of S, assuming the default units in for the function (‰).
100%|██████████| 8/8 [00:00<00:00, 16.88it/s]
Fit summary: ua_func, fitted T, A
8 samples: 8 fits succeeded, 0 failed

Results per sample (value ± standard error):
              T [°C]          A [mol/kg] red. χ² (3 dof)
sample
0       27.17 ± 0.30    (2.32 ± 0.51)e-5            0.00
1       24.48 ± 0.29  (2.896 ± 0.043)e-4            0.95
2       12.06 ± 0.25      (5.1 ± 2.6)e-6            0.00
3       26.00 ± 0.21    (5.46 ± 0.22)e-5            0.77
4       14.31 ± 0.17      (9.7 ± 2.1)e-6            0.01
5       19.95 ± 0.36  (1.934 ± 0.049)e-4            2.59
6       22.36 ± 0.30    (2.23 ± 0.46)e-5            0.03
7       13.76 ± 0.36  (4.149 ± 0.038)e-4            0.71

Correlation between fitted parameters (from the covariance matrix), median over samples (min to max):
  T - A: 0.35 (0.22 to 0.45)
```
The warnings explain that the `DataFrame` gives no units for the tracers or for `S`, so PAGOS assumes the default units of the `TracerModel` being fitted. There is no warning for `p`, because its units are given in the `p unit` column: PAGOS converts the pressures from mbar to atm before fitting.

The actual returned object is a FitDataFrameResult object. The fitted values, their standard errors and the reduced χ² of each fit are returned as a `DataFrame` by `get_results`:
```
>>> fitdf.get_results()
           T     T err         A     A err  red. chi2
0  27.167445  0.297513  0.000023  0.000005   0.004202
1  24.477646  0.286314  0.000290  0.000004   0.953847
2  12.055400  0.250213  0.000005  0.000003   0.000052
3  25.997234  0.209845  0.000055  0.000002   0.768989
4  14.307324  0.168333  0.000010  0.000002   0.014743
5  19.949035  0.363013  0.000193  0.000005   2.592680
6  22.358775  0.298847  0.000022  0.000005   0.027496
7  13.760621  0.360020  0.000415  0.000004   0.713236
```
The actual ground truth that produced the data was quite different to what we fitted. The data were generated with the closed-system equilibration (CE) model, in which the excess air is _fractionated_ by a parameter $F$:
```
        T fitted  T true  A fitted    A true  F true
sample
0          27.17   27.22  2.32e-05  7.71e-05    0.66
1          24.48   25.23  2.90e-04  4.12e-04    0.17
2          12.06   12.06  5.10e-06  2.40e-05    0.78
3          26.00   26.93  5.46e-05  6.60e-04    0.78
4          14.31   14.37  9.70e-06  2.93e-04    0.94
5          19.95   21.74  1.93e-04  4.68e-04    0.38
6          22.36   22.50  2.23e-05  2.86e-04    0.87
7          13.76   14.44  4.15e-04  5.16e-04    0.09
```
So we can see that even though every fit succeeded, and every reduced χ² is acceptable (although we can see that some are certainly extremely small), the UA model underestimates `A` in every sample, often by an order of magnitude, because it cannot describe the fractionation of the excess air. The fitted temperatures are all too low as well: in samples 1, 3, 5 and 7 by several standard errors, up to 1.8 °C in sample 5. A good fit is not proof of the right model!

### Fitting the right model
Let us fit the same data with the CE model instead. It is one of PAGOS's built-in models, and has a third parameter to fit, `F`:
```py
import numpy as np
from pagos.builtin_models import ce_model

init_guesses = {"T":10, "A":1e-4, "F":0.5}
bounds = {"A":(0, np.inf), "F":(0, np.inf)}

fitdf_ce = ce_model.fit_dataframe(data=measdata,
                                  regressors_to_fit=init_guesses,
                                  regr_to_fit_bounds=bounds,
                                  tracers=noblegases)
```
The bounds keep `A` and `F` from becoming negative. Without them, the fit of sample 6 runs away to $A \approx 0$ and $F \approx 18000$: their product stays about the same, so the fit is just as good, but it makes no physical sense (NB: initial guesses outside the bounds raise a `ValueError`). This produces the following output:
```
FIT WARNING: No columns found for the unit on He, Ne, Ar, Kr and Xe, assuming the default units of the function return (mol_gas/kg).
FIT WARNING: No columns found for the unit of S, assuming the default units in for the function (‰).
100%|██████████| 8/8 [00:00<00:00, 14.15it/s]
Fit summary: ce, fitted T, A, F
8 samples: 8 fits succeeded, 0 failed

Results per sample (value ± standard error):
              T [°C]        A [mol/kg]              F red. χ² (2 dof)
sample
0       27.22 ± 0.55       (8 ± 51)e-5      0.7 ± 1.9            0.00
1       25.23 ± 0.56  (4.12 ± 0.79)e-4  0.167 ± 0.076            0.00
2       12.06 ± 0.39      (2 ± 157)e-5         1 ± 14            0.00
3       26.93 ± 0.93    (6.6 ± 6.9)e-4  0.783 ± 0.074            0.00
4       14.37 ± 0.38       (3 ± 18)e-4    0.94 ± 0.20            0.00
5       21.74 ± 0.83    (4.7 ± 1.2)e-4  0.381 ± 0.071            0.00
6       22.50 ± 0.65       (3 ± 12)e-4    0.87 ± 0.31            0.00
7       14.44 ± 0.63  (5.16 ± 0.76)e-4  0.094 ± 0.056            0.00

Correlation between fitted parameters (from the covariance matrix), median over samples (min to max):
  T - A: 0.87 (0.77 to 0.97)
  T - F: 0.84 (0.76 to 0.96)
  A - F: 1.00 (0.99 to 1.00)
```
This time, the fitted values agree with the ground truth:
```
        T fitted  T true  A fitted    A true  F fitted  F true
sample
0          27.22   27.22  7.71e-05  7.71e-05      0.66    0.66
1          25.23   25.23  4.12e-04  4.12e-04      0.17    0.17
2          12.06   12.06  2.40e-05  2.40e-05      0.78    0.78
3          26.93   26.93  6.60e-04  6.60e-04      0.78    0.78
4          14.37   14.37  2.93e-04  2.93e-04      0.94    0.94
5          21.74   21.74  4.68e-04  4.68e-04      0.38    0.38
6          22.50   22.50  2.86e-04  2.86e-04      0.87    0.87
7          14.44   14.44  5.16e-04  5.16e-04      0.09    0.09
```
The reduced χ² values are all zero because the example data were generated from the CE model without any noise. Note the price of the extra parameter, though: the standard errors are larger than for the UA fit, and for `A` and `F` often larger than the values themselves (e.g. sample 2, $A = (2 \pm 157)\times10^{-5}\,\mathrm{mol/kg}$). This is because `A` and `F` are almost perfectly correlated (1.00): the five noble gases can hardly tell a large, strongly fractionated excess air apart from a small, weakly fractionated one.

The bounds we chose matter, though. If we also bound `F` from above, with `bounds = {"A":(0, np.inf), "F":(0, 1)}`, and fit again, the result for sample 1 is quite different (the other samples are unchanged):
```
Results per sample (value ± standard error):
              T [°C]        A [mol/kg]                F red. χ² (2 dof)
sample
...
1         52.7 ± 1.8   (2 ± 2394000)e5  0.5124 ± 0.0047           23.50
...
```
The fit still "succeeded", but with a recharge temperature of 52.7 °C, an absurd amount of excess air, and a reduced χ² of 23.5. The fit has fallen into a second, much worse minimum of χ². For very large `A`, the CE model becomes $C = C^\mathrm{eq}(T)/F$, and for sample 1 the best fit of this form lies at about 53 °C. Which minimum the fit ends in depends on the path it takes from the initial guesses, and the bounds change that path.

## Investigating with Monte Carlo Fitting
A single fit only tells us where the fit ended. A [Monte Carlo fit](Monte%20Carlo%20Fitting.md) fits each sample many times, each time with the tracer values drawn randomly within their errors, and so shows where else the fit can end. Let us do this with the bounds that went wrong, and plot the results for sample 1:
```py
bounds = {"A":(0, np.inf), "F":(0, 1)}

fitdf_mc = ce_model.fit_dataframe(data=measdata,
                                  regressors_to_fit=init_guesses,
                                  regr_to_fit_bounds=bounds,
                                  tracers=noblegases,
                                  nmc=1000)
fitdf_mc.plot_correlations(sample=1)
```
The summary printed by the fit gives, for sample 1:
```
Results per sample (mean ± standard deviation of the draws):
              T [°C]        A [mol/kg]              F
sample
...
1         27.3 ± 7.3     (1.2 ± 4.7)e4    0.19 ± 0.12
...
```
![Monte Carlo results for sample 1, with T unbounded](../img/ce_mc_sample1_T_unbounded.png)

The plot shows two groups of draws. Most of the fits end near the true values, around 25 °C, but 75 of the 1000 end in the second minimum, near 53 °C, with an enormous `A` and $F \approx 0.51$. The mean and standard deviation above mix the two groups, and describe neither of them.

This is an example of where bounds should be applied in retrospect. A recharge temperature of 53 °C is not physically plausible, so we can safely bound `T` to below 30 °C:
```py
bounds = {"T":(-np.inf, 30), "A":(0, np.inf), "F":(0, 1)}

fitdf_mc_T = ce_model.fit_dataframe(data=measdata,
                                    regressors_to_fit=init_guesses,
                                    regr_to_fit_bounds=bounds,
                                    tracers=noblegases,
                                    nmc=1000)
fitdf_mc_T.plot_correlations(sample=1)
```
```
Results per sample (mean ± standard deviation of the draws):
              T [°C]        A [mol/kg]              F
sample
...
1       25.27 ± 0.54  (4.19 ± 0.77)e-4  0.160 ± 0.073
...
```
![Monte Carlo results for sample 1, with T bounded to below 30 °C](../img/ce_mc_sample1_T_bounded.png)

All 1000 draws now end near the true values. Comparing the results for sample 1:

| | T [°C] | A [10⁻⁴ mol/kg] | F |
|---|---|---|---|
| `T` unbounded, all draws | 27.3 ± 7.3 | (1.2 ± 4.7) × 10⁸ | 0.19 ± 0.12 |
| `T` bounded to below 30 °C | 25.27 ± 0.54 | 4.19 ± 0.77 | 0.160 ± 0.073 |
| ground truth | 25.23 | 4.12 | 0.167 |

Here our distributions seem much more well-behaved. Still, there is a pile-up around F=0,where the model would prefer a negative value, but we bounded it at 0 based on scientific insight.

A final note is about the shape of the distributions: the curves show what the distributions would like if they were normally distributed with the same standard deviation as generated by the MC process. We can see, especially in the F-A correlation plot, that they certainly are not Gaussian distributed! Reporting errors on our values as "value ± error" could therefore be misleading.