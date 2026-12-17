# Structural MC
The Monte Carlo capabilities shown thus far only concerned the propagation of errors in the data, through the fitting machinery and into the fit results.

![A Monte Carlo fit: every draw of the data passes through the same fit, giving one set of fit parameters per draw](../img/mc_procedure_diagram.svg)

However, what if we want to nest MC-behaviour inside itself? For example, take the UA model we have seen already:
```py
from pagos.gas import calc_Ceq, abn
from pagos.core import unit_aware

@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"}, "mol_gas/kg"
)
def ua(gas, T, S, p, A):
    return calc_Ceq(gas, T, S, p) + A * abn(gas)
```

The values returned by `calc_Ceq` for the noble gases come from [Jenkins et al. 2019](https://www.sciencedirect.com/science/article/pii/S0304420318303037?via%3Dihub), who state that their forumlae are accurate to within 0.10% for temperatures between 0 to 35 °C and salinities between 0 and 40 permille. Let's imagine you are more sceptical of this and decide to use a 0.5% uncertainty. How can we include this 0.5%?

```py
from pagos.gas import calc_Ceq, abn
from pagos.core import mc, unit_aware
from pagos import TracerModel

@unit_aware(
    {"gas": None, "T": "degC", "S": "permille", "p": "atm", "A": "mol/kg"}, "mol_gas/kg"
)
def ua_mc(gas, T, S, p, A):
    ceq = mc(0.005)(calc_Ceq(gas, T, S, p))
    return ceq + A * abn(gas)

ua_mc_mod = TracerModel(ua_mc)
```
Above we see the solution. PAGOS provides a function, `mc`, which acts as a marker for the fit procedure. Each value wrapped in `mc(std)(...)` will be varied according to a normal distribution on every MC draw, such that it emulates a quantity with a relative error of `std`. In the above example, the equilibrium concentration is varied such that its relative error is 0.5%.

Fitting the new model regularly with `.fit` will not perform MC fitting and will provide the same answers as for the unchanged model:

```py
# dataset and tracers as in the Monte Carlo Fitting chapter
ua_mod = TracerModel(ua)
init_guesses = {"T": 10, "A": 1e-4}

fit_ua = ua_mod.fit_dataframe(data=dataset,
                              regressors_to_fit=init_guesses,
                              tracers=tracers)
fit_ua_structural = ua_mc_mod.fit_dataframe(data=dataset,
                                            regressors_to_fit=init_guesses,
                                            tracers=tracers)

print(fit_ua.get_results().equals(fit_ua_structural.get_results()))
# -> True
```

However, using an MC fit (including the `nmc` argument) will show the difference:

```py
fit_ua_structural_mc = ua_mc_mod.fit_dataframe(data=dataset,
                                               regressors_to_fit=init_guesses,
                                               tracers=tracers,
                                               nmc=10000)
```
```
Monte Carlo fit summary: ua_mc, fitted T, A
20 samples x 10000 draws = 200000 fits: 200000 converged, 0 failed (model not finite), 0 stopped at the maximum number of model evaluations

Results per sample (mean ± standard deviation of the draws):
              T [°C]          A [mol/kg]
sample
0        7.96 ± 0.32  (2.693 ± 0.055)e-4
1       20.12 ± 0.45    (6.36 ± 0.39)e-5
2       14.56 ± 0.39  (1.505 ± 0.044)e-4
3       13.95 ± 0.35    (8.67 ± 0.45)e-5
4       13.22 ± 0.51  (8.803 ± 0.079)e-4
5       21.48 ± 0.36  (1.487 ± 0.042)e-4
6       27.86 ± 0.40    (2.56 ± 0.35)e-5
7        7.64 ± 0.33    (8.54 ± 0.32)e-5
8       19.05 ± 0.32  (1.455 ± 0.038)e-4
9       11.59 ± 0.40    (1.91 ± 0.31)e-5
... and 10 more samples (see get_results())

Spearman rank correlation ρ between fitted parameters, median over samples (min to max):
  T - A: 0.16 (-0.24 to 0.26)

Pearson r² between each source of uncertainty and each fitted parameter, median over samples (min to max):
                                                       T                      A
  He (drawn)                         0.02 (0.01 to 0.04)    0.56 (0.31 to 0.73)
  Ne (drawn)                         0.00 (0.00 to 0.01)    0.11 (0.02 to 0.26)
  Ar (drawn)                         0.11 (0.04 to 0.21)    0.00 (0.00 to 0.01)
  Kr (drawn)                         0.22 (0.09 to 0.40)    0.00 (0.00 to 0.02)
  Xe (drawn)                         0.39 (0.22 to 0.56)    0.02 (0.01 to 0.03)
  S (drawn)                          0.01 (0.00 to 0.04)    0.00 (0.00 to 0.02)
  p (drawn)                          0.09 (0.03 to 0.36)    0.09 (0.02 to 0.45)
  mc(0.005)(cal...) on line 9, He    0.01 (0.00 to 0.01)    0.15 (0.04 to 0.31)
  mc(0.005)(cal...) on line 9, Ne    0.00 (0.00 to 0.00)    0.01 (0.00 to 0.03)
  mc(0.005)(cal...) on line 9, Ar    0.01 (0.00 to 0.03)    0.00 (0.00 to 0.00)
  mc(0.005)(cal...) on line 9, Kr    0.02 (0.01 to 0.09)    0.00 (0.00 to 0.00)
  mc(0.005)(cal...) on line 9, Xe    0.04 (0.01 to 0.10)    0.00 (0.00 to 0.00)
```
The new entries at the end of the Pearson correlation coefficient table indicate new sources of random uncertainty, which come from the `mc` line. We can see that some of the total variation in our samples can be explained with this new source, which was to be expected.

This new _structural_ MC source can be represented graphically like we did before:

![A structural Monte Carlo fit: every draw of the data is fitted with its own draw of the model, giving one set of fit parameters per draw](../img/structural_mc_diagram.svg)

Increasing the uncertainty will, naturally, increase the variation attribution. Here is an example using 2% error instead of 0.5%:
```
...
  mc(0.02)(cal...) on line 9, He    0.03 (0.01 to 0.05)    0.70 (0.38 to 0.86)
  mc(0.02)(cal...) on line 9, Ne    0.00 (0.00 to 0.02)    0.03 (0.00 to 0.17)
  mc(0.02)(cal...) on line 9, Ar    0.07 (0.02 to 0.19)    0.00 (0.00 to 0.01)
  mc(0.02)(cal...) on line 9, Kr    0.14 (0.04 to 0.51)    0.00 (0.00 to 0.01)
  mc(0.02)(cal...) on line 9, Xe    0.31 (0.10 to 0.58)    0.01 (0.00 to 0.02)
```


## Sharing across samples/tracers
By default, when you run `fit_dataframe` with an `nmc` argument, the draws are unique for each tracer but _shared across samples_. This means each sample is perturbed by the exact same `nmc` normal draws. So, by default, there will be built-in 100% correlations **between samples**. This should not be a problem unless relationships between the samples are relevant to you. In that case, you can force independent draws for every sample with the `share` argument. By default, `share` is set to `("samples",)`, but can take any of the following values:

| syntax | behaviour | aliases |
|---|---|---|
| `mc(..., share=("samples",))` | Share draws across samples, independent for each tracer (default) | `("s",)`, `"s"`, `"samples"` |
| `mc(..., share=("tracers",))` | Share draws across tracers, independent for each sample | `("t",)`, `"t"`, `"tracers"` |
| `mc(..., share=("samples", "tracers"))` | Share draws across samples and tracers: one draw for everything | `("tracers", "samples")`, `("s", "t")`, `("t", "s")`, `"st"`, `"ts"`, `"both"` |
| `mc(..., share=())` | Share nothing: independent draws for every sample and tracer | `None`, `""` |
