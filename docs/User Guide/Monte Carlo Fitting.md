# Monte Carlo Fitting
## Foreword
PAGOS provides the capability to use Monte Carlo fitting. It is rather primitive in its conception: for any given model, wiggle the input data according to normal distributions, fit the model to each wiggled dataset, and return the distributions of results.

This is not the fastest way of performing MC analysis (as opposed to, e.g. Hamiltonian MCMC), but it works and is very generalisable to the models possible in PAGOS. You may have already seen the example in the [Modelling chapter](Modelling.md#investigating-with-monte-carlo-fitting). This will provide a more comprehensive overview.

## Simple example
A simple example will rely on data produced by the CE model.
```py
import pandas as pd
import numpy as np

dataset = pd.read_csv("path/to/data.csv")

print(dataset)
```
```
            S     S err            p  ...        Kr err            Xe        Xe err
0   18.255645  0.241868   993.638645  ...  9.158753e-10  1.254547e-08  1.444456e-10
1   15.079320  0.095734  1000.214084  ...  9.764498e-10  8.489488e-09  1.404611e-10
2   23.642249  0.258924   994.350659  ...  8.374371e-10  9.568314e-09  1.642157e-10
3    0.444942  0.004057   996.531538  ...  1.100679e-09  1.168670e-08  1.790330e-10
4   15.821289  0.198382   979.294365  ...  1.503887e-09  1.169093e-08  1.853064e-10
5   12.849962  0.072561   998.726009  ...  9.008258e-10  8.347869e-09  9.907968e-11
6    6.873791  0.075694   999.070395  ...  8.202240e-10  7.276907e-09  8.553942e-11
7   21.136338  0.282548   998.779443  ...  8.778917e-10  1.222219e-08  2.127214e-10
8   15.157161  0.171915  1003.165507  ...  8.000470e-10  8.979374e-09  1.012553e-10
9   10.440931  0.086238  1000.336667  ...  1.476345e-09  1.157776e-08  1.974843e-10
10   7.417581  0.084715   990.907543  ...  8.223387e-10  7.138157e-09  7.614138e-11
11  30.796652  0.256574  1005.698776  ...  1.041937e-09  6.961013e-09  9.579373e-11
12  28.364678  0.326168   992.578690  ...  1.059127e-09  7.606611e-09  7.878168e-11
13  21.263164  0.133428   999.586078  ...  7.005920e-10  7.704425e-09  1.273853e-10
14  12.231479  0.094211  1001.616876  ...  1.040860e-09  9.958237e-09  1.283549e-10
15  33.088895  0.176536   996.364366  ...  8.104129e-10  6.703121e-09  9.979828e-11
16  19.596126  0.115136  1006.820632  ...  7.544287e-10  9.726914e-09  1.219749e-10
17  14.821245  0.159763   998.649360  ...  8.252045e-10  1.061978e-08  1.624014e-10
18  31.261753  0.230600   997.305181  ...  1.277428e-09  9.747558e-09  1.635627e-10
19  11.269918  0.113567   994.126637  ...  1.573405e-09  1.232088e-08  1.433262e-10

[20 rows x 14 columns]
```

We will imagine the scenario where we have just received these data, with no knowledge of which particular model would be apt. We also state from the beginning that:

1. Our tracer concentration measurements are in cc<sub>STP</sub>/g
2. Our salinity measurements are in permille
3. Our pressure measurements are in mbar

We start by testing the UA model. PAGOS comes equipped with UA built-in, so we can just call it up and fit it directly:
```py
from pagos.builtin_models import ua_model

tracers = ["He", "Ne", "Ar", "Kr", "Xe"]

# the data carry no units of their own, so we state them in unit columns
dataset["S unit"] = "permille"
dataset["p unit"] = "mbar"
for tracer in tracers:
    dataset[f"{tracer} unit"] = "ccSTP_g/g"

init_guesses = {"T": 10, "A": 1e-4}

fit_ua = ua_model.fit_dataframe(data=dataset,
                                regressors_to_fit=init_guesses,
                                tracers=tracers)
```
```
OUTPUT:

Fit summary: ua, fitted T, A
20 samples: 20 fits succeeded, 0 failed

Results per sample (value ± standard error):
              T [°C]          A [mol/kg] red. χ² (3 dof)
sample                                                  
0        7.96 ± 0.25  (2.693 ± 0.050)e-4            0.59
1       20.12 ± 0.41    (6.36 ± 0.33)e-5            1.47
2       14.55 ± 0.35  (1.504 ± 0.041)e-4            0.96
3       13.95 ± 0.31    (8.67 ± 0.41)e-5            0.70
4       13.22 ± 0.44  (8.806 ± 0.074)e-4            2.37
5       21.48 ± 0.32  (1.487 ± 0.039)e-4            9.87
6       27.85 ± 0.37    (2.56 ± 0.31)e-5            1.51
7        7.64 ± 0.28    (8.54 ± 0.24)e-5            2.81
8       19.05 ± 0.29  (1.455 ± 0.035)e-4            2.32
9       11.58 ± 0.37    (1.91 ± 0.25)e-5            0.35
... and 10 more samples (see get_results())

Correlation between fitted parameters (from the covariance matrix), median over samples (min to max):
  T - A: 0.29 (0.25 to 0.34)
```

We can look at the entire batch of results like so:
```py
>>> fit_ua.get_results()
            T     T err         A     A err  red. chi2
0    7.962212  0.246790  0.000269  0.000005   0.591624
1   20.117001  0.406820  0.000064  0.000003   1.466200
2   14.547024  0.353053  0.000150  0.000004   0.955298
3   13.948303  0.310790  0.000087  0.000004   0.696311
4   13.222497  0.438369  0.000881  0.000007   2.368314
5   21.475064  0.319299  0.000149  0.000004   9.873693
6   27.854537  0.370230  0.000026  0.000003   1.505155
7    7.637998  0.278242  0.000085  0.000002   2.812021
8   19.046819  0.290568  0.000146  0.000003   2.323816
9   11.579719  0.373228  0.000019  0.000002   0.351508
10  28.252252  0.350835  0.000021  0.000002   0.198499
11  26.412426  0.485863  0.000271  0.000004   1.261905
12  20.465083  0.316570  0.000019  0.000002   1.471780
13  21.740517  0.374907  0.000065  0.000003   4.311149
14  15.182185  0.291042  0.000127  0.000004   7.638494
15  23.908042  0.394812  0.000095  0.000003   3.226927
```

The relative errors of the fitted A range from 1-13%, and for T they are ~0.12% (when normalised to kelvin), so there's quite some variation here. Also, we can see that a few samples, particularly samples 5 and 14, have pretty large reduced χ² values.

Let us use a Monte Carlo procedure to see how sensitive our fit is to measurement errors. We can do this by including an `nmc=...` argument, which specifies the number of Monte Carlo draws. We can safely choose 10,000:
```py
fit_ua_mc = ua_model.fit_dataframe(data=dataset,
                                   regressors_to_fit=init_guesses,
                                   tracers=tracers,
                                   nmc=10000)
```
This should take around 5 seconds for this model and these data, and the result looks like:
```
Monte Carlo fit summary: ua, fitted T, A
20 samples x 10000 draws = 200000 fits: 200000 converged, 0 failed (model not finite), 0 stopped at the maximum number of model evaluations

Results per sample (mean ± standard deviation of the draws):
              T [°C]          A [mol/kg]
sample
0        7.97 ± 0.30  (2.692 ± 0.053)e-4
1       20.13 ± 0.43    (6.36 ± 0.36)e-5
2       14.55 ± 0.36  (1.505 ± 0.041)e-4
3       13.95 ± 0.33    (8.66 ± 0.42)e-5
4       13.23 ± 0.51  (8.805 ± 0.078)e-4
5       21.48 ± 0.33  (1.487 ± 0.040)e-4
6       27.86 ± 0.37    (2.56 ± 0.32)e-5
7        7.64 ± 0.30    (8.54 ± 0.27)e-5
8       19.05 ± 0.30  (1.455 ± 0.035)e-4
9       11.59 ± 0.39    (1.91 ± 0.27)e-5
... and 10 more samples (see get_results())

Spearman rank correlation ρ between fitted parameters, median over samples (min to max):
  T - A: 0.15 (-0.34 to 0.26)

Pearson r² between each source of uncertainty and each fitted parameter, median over samples (min to max):
                                  T                      A
  He (drawn)    0.02 (0.01 to 0.05)    0.71 (0.40 to 0.82)
  Ne (drawn)    0.00 (0.00 to 0.01)    0.13 (0.03 to 0.30)
  Ar (drawn)    0.12 (0.04 to 0.22)    0.00 (0.00 to 0.01)
  Kr (drawn)    0.25 (0.10 to 0.44)    0.00 (0.00 to 0.02)
  Xe (drawn)    0.42 (0.24 to 0.61)    0.02 (0.01 to 0.05)
  S (drawn)     0.01 (0.00 to 0.05)    0.00 (0.00 to 0.03)
  p (drawn)     0.11 (0.03 to 0.40)    0.11 (0.02 to 0.58)
  ```
  From this information we can see some things immediately:
  1. The mean values of the fits are very similar to the single, non-MC fit performed before.
  2. The standard deviations of the resultant distributions are slightly larger than the estimated fit errors from the single fit.
  3. Helium seems to have the largest influence over A, whereas Xe has the largest influence over T.

The results can be accessed as before with `get_results()`:
```
>>> fit_ua_mc.get_results()
{'T': array([[ 8.18856509,  7.88017832,  8.17598508, ...,  8.08506972,
         8.35313444,  7.92668021],
       [20.79221526, 19.75307748, 20.14625452, ..., 19.97894899,
        20.34842841, 20.0970622 ],
       [14.94886412, 14.31225202, 14.53319084, ..., 14.60737203,
        14.01838384, 14.06220112],
       ...,
       [12.80701067, 13.05952218, 12.62800133, ..., 12.61682703,
        13.453767  , 13.07563885],
       [10.96307286, 10.98264189, 11.07173664, ..., 11.60634636,
        11.09567158, 10.9572239 ],
       [ 9.21720488,  9.50024963,  8.78458541, ...,  9.43772206,
         9.2768345 ,  9.07620343]], shape=(20, 10000)), 'A': array([[2.67964130e-04, 2.77996583e-04, 2.77401437e-04, ...,
        2.70364119e-04, 2.67432836e-04, 2.65632487e-04],
       [6.87233688e-05, 6.35253305e-05, 6.43417245e-05, ...,
        6.64784774e-05, 6.51282501e-05, 6.43538565e-05],
       [1.57692784e-04, 1.48881765e-04, 1.44792822e-04, ...,
        1.47735065e-04, 1.54811399e-04, 1.47400816e-04],
       ...,
       [1.98005379e-05, 1.73128764e-05, 1.89031835e-05, ...,
        1.75190300e-05, 1.79729402e-05, 2.07008746e-05],
       [1.82642959e-05, 1.80545541e-05, 1.48731132e-05, ...,
        2.27751501e-05, 1.93967136e-05, 1.86902045e-05],
       [8.30646080e-05, 8.24727764e-05, 7.84086865e-05, ...,
        9.44252396e-05, 8.43499201e-05, 8.15064218e-05]],
      shape=(20, 10000))}
```
We can see that this is an unwieldy mess, because it returns the entire arrays of MC results (in this case, two 10,000 x 20 arrays!).

## Plotting distributions
You can plot histograms of your MC distributions like so:
```
from matplotlib import pyplot as plt
fit_ua_mc.plot_correlations(sample=0)
plt.show()
```
![Monte Carlo results of the UA fit for sample 0](../img/ua_mc_sample0.png)
In the plot, we can see that the distributions are remarkably Gaussian in shape (the red lines show perfect Gaussian distributions with standard deviation equal to that of the fit parameter distributions). We also can see that, for this sample, there is no correlation between fitted variables. The distributions for all other samples look similar to this, as it turns out for this data set.

To change the number of bins displayed per (1D) histogram, pass `bins=<# bins>` as an argument to `plot_correlations`.

## Experimenting with different models
We may now decide that the UA model is not the most appropriate model to use (indeed it is not, as we generated the data using CE - but the imaginary scientist performing the analysis here doesn't know this, of course). The astute researcher now decides to run an analysis using the CE model:
```py
from pagos.builtin_models import ce_model

init_guesses = {"T": 10, "A": 1e-4, "F": 0.5}
bounds = {"A": (0, np.inf), "F": (0, np.inf)}

fit_ce = ce_model.fit_dataframe(data=dataset,
                                regressors_to_fit=init_guesses,
                                regr_to_fit_bounds=bounds,
                                tracers=tracers)
```
The bounds stop `A` and `F` from becoming negative, which would make no physical sense.
```
OUTPUT:

Fit summary: ce, fitted T, A, F
20 samples: 20 fits succeeded, 0 failed

Results per sample (value ± standard error):
              T [°C]        A [mol/kg]                      F red. χ² (2 dof)
sample
0        8.12 ± 0.43    (3.2 ± 1.0)e-4            0.09 ± 0.16            0.78
1       20.12 ± 0.57       (6 ± 20)e-5    (4 ± 3853015812)e-9            2.20
2       15.52 ± 0.83    (4.3 ± 2.3)e-4            0.45 ± 0.13            0.17
3       13.95 ± 0.55       (9 ± 23)e-5  (1 ± 11625507392)e-11            1.04
4       14.86 ± 0.86  (1.12 ± 0.10)e-3          0.061 ± 0.021            0.32
5         24.5 ± 1.0  (1.05 ± 0.37)e-3          0.606 ± 0.035            2.50
6         28.3 ± 1.2       (6 ± 18)e-4            0.90 ± 0.11            1.88
7        8.33 ± 0.69    (4.9 ± 4.0)e-4            0.66 ± 0.11            2.70
8       20.04 ± 0.62    (4.3 ± 1.7)e-4          0.476 ± 0.094            1.38
9       11.63 ± 0.57    (1.2 ± 9.5)e-4              0.8 ± 1.2            0.51
... and 10 more samples (see get_results())

Correlation between fitted parameters (from the covariance matrix), median over samples (min to max):
  T - A: 0.88 (0.51 to 1.00)
  T - F: 0.86 (-0.82 to 0.96)
  A - F: 1.00 (-1.00 to 1.00)
```
The reduced χ² values of samples 5 and 14 have dropped, but some samples (e.g. 1, 3 and 9) have clearly not successfully fitted.

Let us see what Monte Carlo makes of this:
```py
fit_ce_mc = ce_model.fit_dataframe(data=dataset,
                                   regressors_to_fit=init_guesses,
                                   regr_to_fit_bounds=bounds,
                                   tracers=tracers,
                                   nmc=10000)
```
This takes around 30 seconds:
```
Monte Carlo fit summary: ce, fitted T, A, F
20 samples x 10000 draws = 200000 fits: 200000 converged, 0 failed (model not finite), 0 stopped at the maximum number of model evaluations

Results per sample (mean ± standard deviation of the draws):
              T [°C]        A [mol/kg]              F
sample
0        8.21 ± 0.41  (3.45 ± 0.90)e-4    0.10 ± 0.10
1         20.8 ± 1.7         46 ± 1489    0.20 ± 0.32
2       15.61 ± 0.83    (4.7 ± 2.4)e-4    0.41 ± 0.16
3       14.13 ± 0.46      (3 ± 241)e-3    0.21 ± 0.27
4            20 ± 14    (2.6 ± 4.3)e-3  0.077 ± 0.059
5       24.57 ± 0.93  (1.11 ± 0.37)e-3  0.602 ± 0.032
6       28.42 ± 0.62         54 ± 2273    0.79 ± 0.32
7        8.39 ± 0.53    (5.4 ± 3.2)e-4    0.63 ± 0.13
8       20.09 ± 0.66    (4.5 ± 1.9)e-4    0.44 ± 0.14
9       11.73 ± 0.47         27 ± 1283    0.53 ± 0.46
... and 10 more samples (see get_results())

Spearman rank correlation ρ between fitted parameters, median over samples (min to max):
  T - A: 0.75 (-0.04 to 0.93)
  T - F: 0.60 (-0.12 to 0.89)
  A - F: 0.92 (0.18 to 1.00)

Pearson r² between each source of uncertainty and each fitted parameter, median over samples (min to max):
                                  T                      A                      F
  He (drawn)    0.00 (0.00 to 0.07)    0.00 (0.00 to 0.07)    0.05 (0.01 to 0.18)
  Ne (drawn)    0.01 (0.00 to 0.07)    0.01 (0.00 to 0.13)    0.04 (0.00 to 0.28)
  Ar (drawn)    0.08 (0.00 to 0.25)    0.08 (0.00 to 0.53)    0.26 (0.01 to 0.45)
  Kr (drawn)    0.01 (0.00 to 0.20)    0.01 (0.00 to 0.10)    0.00 (0.00 to 0.05)
  Xe (drawn)    0.60 (0.04 to 0.79)    0.08 (0.00 to 0.34)    0.17 (0.03 to 0.28)
  S (drawn)     0.00 (0.00 to 0.02)    0.00 (0.00 to 0.00)    0.00 (0.00 to 0.00)
  p (drawn)     0.01 (0.00 to 0.33)    0.00 (0.00 to 0.00)    0.00 (0.00 to 0.02)
```

1. For most samples, `T` is about as well constrained as in the single fit, and is still mostly determined by Xe. Sample 4 is an exception.
2. For samples 1, 6 and 9, the mean `A` is absurd (27 to 54 mol/kg!). A few draws run away to enormous `A`, and these dominate the mean and standard deviation. The medians, from `np.median(fit_ce_mc.get_results("A"), axis=1)`, are sensible: 6.6e-5, 6.3e-4 and 1.2e-4 mol/kg.
3. `F` is mostly affected by Ar.

Sample 5, which UA fitted worst, now looks like this:
```py
fit_ce_mc.plot_correlations(sample=5)
plt.show()
```
![Monte Carlo results of the CE fit for sample 5](../img/ce_mc_sample5.png)
The distributions are still roughly (in 1D) Gaussian, but unlike with UA, the fitted parameters are strongly correlated with one another: more excess air can be compensated by more fractionation and a higher temperature. Note also that the fitted `T` is about 3 °C higher than with UA, far outside the errors of either fit. The choice of model matters!

## Local minima
Sample 4 is not so well-behaved:
```py
fit_ce_mc.plot_correlations(sample=4)
plt.show()
```
![Monte Carlo results of the CE fit for sample 4, with T unbounded](../img/ce_mc_sample4_T_unbounded.png)
About 11% of the draws end up on an "island" far away from the rest, at around 60 °C, with an excess air of about 0.015 mol/kg and F ≈ 0.24. This is a local minimum of χ²: the draws on the island have a median χ² of 89, against 1.9 for the rest (close to the 2 degrees of freedom, as expected for a good fit). These draws push the standard deviation of `T` from 0.86 °C to 14 °C. A recharge temperature of 60 °C is not physically plausible, so we can bound `T` to below 40 °C to keep the fit off the island:
```py
bounds = {"T": (-np.inf, 40), "A": (0, np.inf), "F": (0, np.inf)}

fit_ce_mc = ce_model.fit_dataframe(data=dataset,
                                   regressors_to_fit=init_guesses,
                                   regr_to_fit_bounds=bounds,
                                   tracers=tracers,
                                   nmc=10000)
fit_ce_mc.plot_correlations(sample=4)
plt.show()
```
![Monte Carlo results of the CE fit for sample 4, with T bounded to below 40 °C](../img/ce_mc_sample4_T_bounded.png)
The island is almost gone, and the 95% range of `T` has shrunk from 13–61 °C to 13.3–17.4 °C. Note, however, that some draws (2.2%) are now stuck against the bound at 40 °C. They still inflate the standard deviation to 3.8 °C, so it is worth looking at the plot rather than just the summary: the median and 95% range are more robust here.

As a final attempt, we can bound both `T` and `F` pretty much to where we have seen the most samples are clustering.
```py
init_guesses = {"T": 10, "A": 1e-4, "F": 0.05}
bounds = {"T": (-np.inf, 20), "A": (0, np.inf), "F": (0, 0.15)}

fit_ce_mc_4 = ce_model.fit_dataframe(data=dataset.loc[[4]],
                                     regressors_to_fit=init_guesses,
                                     regr_to_fit_bounds=bounds,
                                     tracers=tracers,
                                     nmc=10000)
fit_ce_mc_4.plot_correlations(sample=4)
plt.show()
```
Note that the initial guess for `F` must now lie within its bounds, so we lower it from 0.5 to 0.05.

![Monte Carlo results of the CE fit for sample 4, with T bounded to below 20 °C and F to below 0.15](../img/ce_mc_sample4_TF_bounded.png)
Now no draws end up on the island or against the upper bounds, and the distributions are close to Gaussian again. The standard deviation of `T` is 0.88 °C, in line with the 0.86 °C of the single fit.

## Exporting the generated data
For further analysis, you may wish to export your MC draws. This can be done with `get_draws()`, which returns a DataFrame, indexed by sample and draw, which can be further manipulated or exported as a csv, etc. The columns are organised into: `drawn`, the drawn inputs; `mc`, the factors manually drawn with `mc()` or `fixmc()` (see [the next section](./Structural%20MC.md)); `fitted`, the fitted parameters; and `fit`, the fit quality information (χ², red. χ², MINPACK info code and # function evaluations).
```py
mc_draws_ua = fit_ua_mc.get_draws()
print(mc_draws_ua)
```
```
                    drawn                          ...       fit
                       He            Ne        Ar  ... red. chi2 info nfev
sample draw                                        ...
0      0     3.251764e-09  1.303633e-08  0.000018  ...  2.443081    3   16
       1     3.231689e-09  1.308612e-08  0.000018  ...  1.510309    1   10
       2     3.273811e-09  1.318118e-08  0.000018  ...  1.430896    1   10
       3     3.354440e-09  1.308688e-08  0.000019  ...  0.341521    1   13
       4     3.359162e-09  1.311087e-08  0.000018  ...  1.404736    1   13
...                   ...           ...       ...  ...       ...  ...  ...
19     9995  2.361918e-09  9.750539e-09  0.000017  ...  1.156911    1   10
       9996  2.438863e-09  1.040450e-08  0.000017  ...  1.302271    1   10
       9997  2.346915e-09  9.731397e-09  0.000017  ...  1.673540    1   10
       9998  2.363496e-09  9.935886e-09  0.000017  ...  4.546476    1   10
       9999  2.382400e-09  1.001239e-08  0.000017  ...  2.805114    1   10

[200000 rows x 13 columns]
```