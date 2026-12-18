# Usage
This is a relatively abridged version of the information you can find in `example scripts`.
## How quantities are defined in PAGOS
Quantities used in PAGOS may contain units. Functions in PAGOS are designed for use with `Quantity` objects from [Pint](https://pint.readthedocs.io/en/stable/), but can also be used with regular Python datatypes. The following code produces such a quantity representing the speed 11.2 m/s.
```py
from pagos import pQ
mySpeed = pQ(11.2, 'm/s')
print(mySpeed)
# -> 11.2 meter / second
print(mySpeed.to("km/hr"))
# -> 40.32 kilometer / hour
```
`pQ` is a shortcut to create a `PAGOSQuantity` object, which stores value and unit data, just as Pint `Quantity`s, but with some editions for PAGOS.

## Water property calculations
The properties of seawater and various gases can be calculated with the `water` and `gas` modules. For example, calculating the density of water at a given temperature and salinity:
```py
from pagos import water as pwater
from pagos import pQ

myTemp1 = pQ(10, 'degC')
mySal1 = pQ(30, 'permille')

myDensity1 = pwater.calc_dens(myTemp1, mySal1)
myDensity2 = pwater.calc_dens(10, 30) # <- default units of degC and permille assumed

print(myDensity1)
print(myDensity2)
# -> 1023.0511189339445 kilogram / meter ** 3
# -> 1023.0511189339445 kilogram / meter ** 3
```
We can see that the water property function has default, assumed units for any given float arguments. You can see these by accessing the `default_units_in` and `units_out` methods:

```py
print(pwater.calc_dens.default_units_in)
# -> {'T': <Unit('degree_Celsius')>, 'S': <Unit('permille')>}
print(pwater.calc_dens.units_in)
# -> kilogram / meter ** 3
```
or in the docstrings of the respective functions: 
```
console:

>>> help(pwater.calc_dens)
Help on function calc_dens in module pagos.water:

calc_dens(T: float | PAGOSQuantity, S: float | PAGOSQuantity) -> PAGOSQuantity
    Calculate density of seawater at a given temperature and salinity, according to Gill 1982.

    ## Units
        **default units in** — `T`:°C, `S`:‰
        **default units out** — kg/m³

    ...
```

PAGOS will also automatically convert units of a different kind:

```py
myTemp2 = pQ(283.15, 'K')
mySal2 = pQ(3, 'percent')

myDensity3 = pwater.calc_dens(myTemp2, mySal2)

print(myDensity3)
# -> 1023.0511189339445 kilogram / meter ** 3
```

Other properties available to be calculated for water are vapour pressure over the water and kinematic viscosity of the water, given temperature and salinity:
```py
myVapourPres = pwater.calc_vappres(myTemp1)
myKinVisc = pwater.calc_kinvisc(myTemp1, mySal1)
print(myVapourPres)
print(myKinVisc)
# -> 12.272370555643239 millibar
# -> 1.3516218130144556e-06 meter ** 2 / second
```
## Gas property calculations 
Much like the bulk water properties, properties of gases dissolved in water can also be calculated. These are dependent on the species of gas we are interested in:
```py
from pagos.gas import calc_Sc

# Schmidt number of Ar at T = 10 degC, S = 20 permille
print(calc_Sc("Ar", 10, 20))
# -> 736.0349109865415 dimensionless
# Same calculation for SF6
print(calc_Sc("SF6", pQ(283.15, 'K'), 20))
# -> 1905.2510106382979 dimensionless
```
Like the functions from `water`, these functions have default units in and out, which can be similarly accessed (see [previous section](#water-property-calculations)).

There are also property-getters for gases, e.g. for molar volume or abundance:
```py
from pagos.gas import abn, molvol
# Atmospheric abundance (property)
print(abn("Ar"))
# -> 0.00934 mole_Ar / mole
# Molar volume (property)
print(molvol("He"))
# -> 22425.8703182828 cubic_centimeter_STP_He / mole_He
```


## Creating and fitting models
### Designing a model
The real power of PAGOS is in its gas exchange modelling capabilities. PAGOS allows for easy user-definition of gas exchange models. Say we wanted to implement a simple unfractionated excess air (UA) model (that is, equilibrium concentration $C^\mathrm{eq}$ "topped up" with an excess air component):

$$
C_\mathrm{gas}^\mathrm{UA}(T, S, p, A) = C_\mathrm{gas}^\mathrm{eq}(T, S, p) + A\cdot z,
$$

where $A$ is in the units of $C^\mathrm{eq}_\mathrm{gas}$ and $z$ is the atmospheric abundance of the gas. We could implement it very simply like this:
```py
from pagos.gas import calc_Ceq, abn

def ua_func(gas, T, S, p, A):
    Ceq = calc_Ceq(gas, T, S, p) # -> mol_gas / kg
    z = abn(gas) # -> mol_gas / mol
    return Ceq + A * z
```

PAGOS provides a [`TracerModel`](../User%20Guide/Modelling.md#tracermodel-objects) object to contain all the unit information and fitting methods that we require:

```py
from pagos.modelling import TracerModel

uaModel = TracerModel(ua_func, default_units_in={'gas':None, 'T':'degC', 'S':'permille', 'p':'atm', 'A':'mol/kg'}, default_units_out='mol_g/kg')
```

The first argument is the our model's function, the second are the units in that the `TracerModel` expects, and the third are the units to which the result should be converted. The `_g` suffix on the output units stands for "generic gas": the model will produce concentrations of a gas, but the gas can vary, and conversions will depend on which gas we are interested in!

The function that the `TracerModel` was constructed with can be accessed with `run` and the argument structure of the supplied function:
```
runresult1 = uaModel.run('Ar', 10, 0, 1, 1e-5)
print(runresult1)
# -> 1.7436443721141106e-05 mole_Ar / kilogram
runresult2 = uaModel.run('Kr', 34, 29, 0.95, 3e-3)
print(runresult2)
# -> 5.239043205541309e-09 mole_Kr / kilogram
```
### Fitting models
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
# Fit summary: ua_func, fitted T, A
# Fit succeeded. (10 model evaluations)
# red. χ² = 0.57 (3 degrees of freedom)

# Results (value ± standard error):
#   T [°C]      10.14 ± 0.17
#   A [mol/kg]  (2.049 ± 0.032)e-4

# Correlation between fitted parameters (from the covariance matrix):
#   T - A: 0.38
```
The result is a `MinimizerResult` object from [LMFIT](https://lmfit.github.io/lmfit-py/). The fitted values can be accessed via the `params` attribute, and can be nicely displayed thus:
```
>>> fit.params.pretty_print()
Name     Value   Min   Max    Stderr    Vary    Expr    Brute_Step
A    0.0002049  -inf   inf 2.425e-06    True    None          None
S           23  -inf   inf         0   False    None          None
T        10.14  -inf   inf    0.1271    True    None          None
p            1  -inf   inf         0   False    None          None
```

### Fitting models to a `DataFrame`
Normally, you will have more than just one sample to fit, usually in the form of a table. `TracerModel`s can read [pandas](https://pandas.pydata.org/) `DataFrame` objects and fit all the rows using the `fit_dataframe` method.
Let's say we have the following data:

```
>>> import pandas as pd
>>> measdata = pd.read_csv('path/to/data/table')
>>> measdata.head()
             He        He err            Ne  ...            Xe        Xe err          S            p
0  1.863997e-09  3.710957e-11  7.311210e-09  ...  2.944933e-10  2.435486e-12  28.948283  1024.466872
1  3.344264e-09  2.736648e-11  1.268815e-08  ...  3.607841e-10  3.178305e-12  16.287310  1011.725550
2  1.766418e-09  1.873770e-11  7.389668e-09  ...  4.305300e-10  4.705975e-12  33.624105  1011.753259
3  1.941886e-09  1.243303e-11  7.618346e-09  ...  2.882416e-10  1.587661e-12  32.784463   992.085855
4  1.757737e-09  3.080808e-11  7.280348e-09  ...  3.985973e-10  2.320222e-12  31.509290   989.647190
```

To fit all these samples (rows) with one command, we can use `fit_dataframe`, with much the same structure as `fit`:

```py
init_guesses = {"T":10, "A":0}
noblegases = ['He', 'Ne', 'Ar', 'Kr', 'Xe']

fitdf = uaModel.fit_dataframe(data=measdata,
                              regressors_to_fit=init_guesses, 
                              tracers=noblegases)
```
This produces the following output:
```
FIT WARNING: No columns found for the unit on He, Ne, Ar, Kr and Xe, assuming the default units of the function return (mol_g/kg).
FIT WARNING: No columns found for the unit of S and p, assuming the default units in for the function (permille and atm).
100%|████████████████████████████| 8/8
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
The warnings explain that the user did not explicitly give unit information in the columns of the DataFrame, but PAGOS will attempt to infer them from the `TracerModel` being fitted. The fitted values, their standard errors and the reduced χ² of each fit are returned as a `DataFrame` by `get_results()`:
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
In this case, the example data was generated from a slightly different model, so the results here will not be exactly right. But nevertheless the model does quite well and the uncertainties look nominally small.

We may want to check if this is actually correct by running a Monte Carlo analysis. This way, we brute-force calculating the errors properly:
```py
fitdf_mc = uaModel.fit_dataframe(data=measdata,
                                 regressors_to_fit=init_guesses, 
                                 tracers=noblegases,
                                 nmc=10000)
```
With the new `nmc` argument, we specify that we want to run an MC simulation 10000 times. The result looks like this:
```
FIT WARNING: No columns found for the unit on He, Ne, Ar, Kr and Xe, assuming the default units of the function return (mol_gas/kg).
FIT WARNING: No columns found for the unit of S, assuming the default units in for the function (‰).
MC WARNING: No columns found for the error on S and p, setting all such errors to zero.

Monte Carlo fit summary: ua_func, fitted T, A
8 samples x 10000 draws = 80000 fits: 80000 converged, 0 failed (model not finite), 0 stopped at the maximum number of model evaluations

Results per sample (mean ± standard deviation of the draws):
              T [°C]          A [mol/kg]
sample
0       27.17 ± 0.29    (2.32 ± 0.50)e-5
1       24.47 ± 0.28  (2.897 ± 0.043)e-4
2       12.05 ± 0.25      (5.1 ± 2.6)e-6
3       26.00 ± 0.21    (5.46 ± 0.22)e-5
4       14.31 ± 0.17      (9.7 ± 2.1)e-6
5       19.95 ± 0.36  (1.934 ± 0.049)e-4
6       22.36 ± 0.30    (2.23 ± 0.46)e-5
7       13.76 ± 0.36  (4.148 ± 0.038)e-4

Spearman rank correlation ρ between fitted parameters, median over samples (min to max):
  T - A: 0.34 (0.22 to 0.44)

Pearson r² between each source of uncertainty and each fitted parameter, median over samples (min to max):
                                  T                      A
  He (drawn)    0.03 (0.01 to 0.09)    0.50 (0.13 to 0.87)
  Ne (drawn)    0.01 (0.00 to 0.04)    0.43 (0.12 to 0.82)
  Ar (drawn)    0.09 (0.02 to 0.31)    0.01 (0.00 to 0.05)
  Kr (drawn)    0.17 (0.06 to 0.30)    0.00 (0.00 to 0.01)
  Xe (drawn)    0.65 (0.41 to 0.89)    0.04 (0.01 to 0.05)
```
We can see directly that the error estimates provided by the single fit were accurate: the standard deviations of the draws agree with them to within a few percent. For a more visual representation, we can plot the results for a single sample:
```py
from matplotlib import pyplot as plt
fig = fitdf_mc.plot_correlations(sample=0)
plt.show()
```
![Example Correlation Plot](../img/Example%20Correlation%20Plot%20UA.png)

The vertical red lines and cross represent the mean of the MC results. The curves are what a gaussian would look like, if it had the same standard deviation as the MC samples (here it is obvious that a gaussian is an extremely good approximation). The ellipses are the 1σ, 2σ and 3σ contours of the joint gaussian distributions.

In the above example, a slight correlation is present between the fitted A and T variables, with a Spearman's Rank coefficient of 0.39.