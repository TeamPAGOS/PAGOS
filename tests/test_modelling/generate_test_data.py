"""Generates simulated test data for the built-in models: tests/assets/data_for_<MODEL>.csv.

Each sample is a forward run of the model. Its parameters are drawn uniformly within
physical ranges, and the tracer concentrations are written exactly as the model
computes them, so fits to this data must recover the parameters. The tracer errors
are 0.5-2% of the concentrations.

Run from the repository root: python tests/test_modelling/generate_test_data.py
"""

import numpy as np
import pandas as pd

from pagos.builtin_models import (
    ce_model,
    dwarf_model,
    od_model,
    pd_model,
    pr_model,
    qs_dwarf_model,
    taylor_swif_model,
    taylor_swift_model,
    ua_model,
)

N_SAMPLES = 8
TRACERS = ["He", "Ne", "Ar", "Kr", "Xe"]

# physical ranges (low, high) of the parameters, in the units written to the files
RANGES = {
    "T": (4, 30),  # degC
    "S": (0, 35),  # permille
    "p": (980, 1040),  # mbar
    "A": (0, 1e-3),  # mol/kg
    # dimensionless parameters, strictly between 0 and 1 (see draw_parameter)
    "FPR": (0, 1),
    "FPD": (0, 1),
    "beta": (0, 1),
    "POD": (0, 1),
    "F": (0, 1),
}

# the sea-ice models (Hubner et al. 2026) are given near-freezing, marine ranges
ICE_RANGES = RANGES | {
    "T": (-2, 4),  # degC, recharge/inflow temperature
    "T_m": (-2, 0),  # degC, in-situ temperature
    "S": (30, 35),  # permille
    "zeta": (0, 1e-3),  # mol/kg
    # dimensionless parameters, strictly between 0 and 1 (see draw_parameter)
    "R": (0, 1),
    "omega": (0, 1),
}

MODELS = {"UA": ua_model, "PR": pr_model, "PD": pd_model, "OD": od_model, "CE": ce_model}
ICE_MODELS = {
    "TAYLOR_SWIF": taylor_swif_model,
    "TAYLOR_SWIFT": taylor_swift_model,
    "DWARF": dwarf_model,
    "QS_DWARF": qs_dwarf_model,
}

# a fixed seed, so that running the script again gives the same files
rng = np.random.default_rng(seed=2026)


def draw_parameter(name: str, ranges: dict) -> np.ndarray:
    low, high = ranges[name]
    values = rng.uniform(low, high, size=N_SAMPLES)
    # uniform() can return `low` itself: redraw those, so that every value is strictly
    # above the lower bound (it is always strictly below the upper bound)
    while np.any(values == low):
        values[values == low] = rng.uniform(low, high, size=np.sum(values == low))
    return values


# the ice models come after the others, so that adding them did not change the
# random numbers drawn for the others (and so their files)
for model_name, model in (MODELS | ICE_MODELS).items():
    ranges = ICE_RANGES if model_name in ICE_MODELS else RANGES
    parameters = model.modelfunc_params[1:]  # all but the gas
    data = pd.DataFrame({p: draw_parameter(p, ranges) for p in parameters})
    data["p unit"] = "mbar"

    for tracer in TRACERS:
        # concentrations in the model's default units out (mol/kg of the tracer)
        data[tracer] = [
            model.run(tracer, **row, units_in={"p": "mbar"}).magnitude
            for row in data[parameters].to_dict("records")
        ]
        data[f"{tracer} err"] = data[tracer] * rng.uniform(0.005, 0.02, size=N_SAMPLES)

    data.to_csv(f"tests/assets/data_for_{model_name}.csv", index=False)
