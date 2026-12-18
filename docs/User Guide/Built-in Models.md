# Built-in Models
PAGOS comes with several pre-defined gas exchange models from the literature, in `pagos.builtin_models`. Each one is available in two forms:

- as a `TracerModel`, e.g. `ce_model`, ready for `fit`, `fit_dataframe` and `run` (see [Modelling](Modelling.md));
- as the unit-aware function itself, e.g. `ce`, to use inside your own models (as in [Structural MC](Structural%20MC.md)).

For example, the closed-system equilibrium (CE) model:
```py
from pagos.builtin_models import ce_model

# gas, T, S, p, A, F
print(ce_model.run("Ne", 10, 30, 1, 1e-4, 0.2, units_out="ccSTP_g/g"))
```
```
2.010734482857843e-07 cubic_centimeter_STP_Ne / gram
```
Here is a summary table:

| model | `TracerModel` | function | parameters (after `gas`) | reference |
|---|---|---|---|---|
| Unfractionated excess air (UA) | `ua_model` | `ua` | `T`, `S`, `p`, `A` | [Jung and Aeschbach 2018](https://doi.org/10.1016/j.envsoft.2018.02.004) |
| Partial re-equilibration (PR) | `pr_model` | `pr` | `T`, `S`, `p`, `A`, `FPR`, `beta` | [Jung and Aeschbach 2018](https://doi.org/10.1016/j.envsoft.2018.02.004) |
| Partial degassing (PD) | `pd_model` | `pd` | `T`, `S`, `p`, `A`, `FPD`, `beta` | [Jung and Aeschbach 2018](https://doi.org/10.1016/j.envsoft.2018.02.004) |
| Oxygen depletion (OD) | `od_model` | `od` | `T`, `S`, `p`, `A`, `POD` | [Jung and Aeschbach 2018](https://doi.org/10.1016/j.envsoft.2018.02.004) |
| Closed-system equilibration (CE) | `ce_model` | `ce` | `T`, `S`, `p`, `A`, `F` | [Jung and Aeschbach 2018](https://doi.org/10.1016/j.envsoft.2018.02.004) |
| Taylor_SWIF | `taylor_swif_model` | `taylor_swif` | `T`, `S`, `p`, `A`, `R` | [Hubner et al. 2026](https://doi.org/10.1029/2025JC023940) |
| Taylor_SWIFT | `taylor_swift_model` | `taylor_swift` | `T`, `S`, `p`, `A`, `R` | [Hubner et al. 2026](https://doi.org/10.1029/2025JC023940) |
| DWARF | `dwarf_model` | `dwarf` | `T`, `S`, `p`, `zeta`, `omega` | [Hubner et al. 2026](https://doi.org/10.1029/2025JC023940) |
| QS-DWARF | `qs_dwarf_model` | `qs_dwarf` | `T`, `T_m`, `S`, `p`, `zeta`, `omega` | [Hubner et al. 2026](https://doi.org/10.1029/2025JC023940) |

This list is work in progress, and PAGOS will implement more gases and exchange models in future releases!