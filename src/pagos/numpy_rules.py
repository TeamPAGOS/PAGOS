"""
Unit rules for NumPy functions, used by the AST rewriter in core.

Each rule says how the units of a NumPy function's arguments are handled, and what
the units of its result are. The rules follow Pint (pint/facets/numpy/numpy_func.py),
so a function gives the same units in fast mode as with Pint quantities.

Input rules:
    None                no conversion, units are ignored
    "all_consistent"    all arguments converted to the units of the first argument
    a unit string       all arguments converted to that unit, e.g. "radian" for np.sin

Output rules:
    "match_input"       units of the first argument
    an operation name   computed by Pint's get_op_output_unit, see OUTPUT_OPERATIONS
    a unit string       that unit, e.g. "radian" for np.arcsin, or "dimensionless"
                        for results that Pint gives as plain numbers, e.g. np.isnan,
                        np.argmax
"""

import numpy as np
from pint.facets.numpy.numpy_func import (
    copy_units_output_ufuncs,
    get_op_output_unit,
    matching_input_bare_output_ufuncs,
    matching_input_copy_units_output_ufuncs,
    matching_input_set_units_output_ufuncs,
    op_units_output_ufuncs,
    set_units_ufuncs,
    strip_unit_input_output_ufuncs,
)

from pagos.units import ureg

# Output rules that are operations, worked out by get_op_output_unit, e.g.
# "sqrt": m^2 -> m, "delta": degC -> delta_degC, "variance": kg -> kg^2.
# (Pint also has "size", for np.prod: its units depend on the length of the array,
# which is not known before the function runs, so it is left out.)
OUTPUT_OPERATIONS = {
    "sum",
    "mul",
    "delta",
    "delta,div",
    "div",
    "invdiv",
    "variance",
    "square",
    "sqrt",
    "cbrt",
    "reciprocal",
}


# Ufuncs, e.g. np.exp or np.maximum: ALL arguments carry units.
# name: (input rule, output rule). Built from Pint's lists, in the same order as Pint.
UFUNC_RULES = {}
for name in strip_unit_input_output_ufuncs:
    UFUNC_RULES[name] = (None, "dimensionless")
for name in matching_input_bare_output_ufuncs:
    UFUNC_RULES[name] = ("all_consistent", "dimensionless")
for name, out_unit in matching_input_set_units_output_ufuncs.items():
    UFUNC_RULES[name] = ("all_consistent", out_unit)
for name, (in_unit, out_unit) in set_units_ufuncs.items():
    UFUNC_RULES[name] = (in_unit, out_unit)
for name in matching_input_copy_units_output_ufuncs:
    UFUNC_RULES[name] = ("all_consistent", "match_input")
for name in copy_units_output_ufuncs:
    UFUNC_RULES[name] = (None, "match_input")
for name, operation in op_units_output_ufuncs.items():
    UFUNC_RULES[name] = (None, operation)
# Pint writes these two out by hand, but they follow the same pattern
UFUNC_RULES["add"] = ("all_consistent", "match_input")
UFUNC_RULES["subtract"] = ("all_consistent", "match_input")
# Pint's lists also contain names that are not ufuncs (e.g. "sum", "mean"), because
# Pint uses the same lists for methods like q.sum(). Those are left out here, and
# handled in FUNCTION_OUTPUT_RULES below instead.
UFUNC_RULES = {
    name: rule
    for name, rule in UFUNC_RULES.items()
    if isinstance(getattr(np, name, None), np.ufunc)
}


# Other NumPy functions, e.g. np.sum or np.mean: only the FIRST argument carries
# units. Further arguments (axis, q, repeats...) are plain numbers, and the first
# argument is never converted, so only the output rule is needed.
# name: output rule
FUNCTION_OUTPUT_RULES = {}
for name in (
    "mean",
    "nanmean",
    "average",
    "median",
    "nanmedian",
    "percentile",
    "nanpercentile",
    "quantile",
    "nanquantile",
    "max",
    "min",
    "amax",
    "amin",
    "nanmax",
    "nanmin",
    "ptp",
    "sort",
    "round",
    "around",
    "copy",
    "ravel",
    "reshape",
    "transpose",
    "squeeze",
    "swapaxes",
    "take",
    "repeat",
    "roll",
    "flip",
    "diagonal",
    "trace",
):
    FUNCTION_OUTPUT_RULES[name] = "match_input"
# "sum" raises for offset units: adding two temperatures in degC is not defined
for name in ("sum", "nansum", "cumsum", "nancumsum"):
    FUNCTION_OUTPUT_RULES[name] = "sum"
# "delta" gives differences, so degC -> delta_degC
for name in ("std", "nanstd", "diff", "ediff1d"):
    FUNCTION_OUTPUT_RULES[name] = "delta"
for name in ("var", "nanvar"):
    FUNCTION_OUTPUT_RULES[name] = "variance"
# these return indices: plain numbers in Pint, so dimensionless here
for name in ("argmax", "argmin", "argsort"):
    FUNCTION_OUTPUT_RULES[name] = "dimensionless"


def get_numpy_rule(f) -> tuple | None:
    """Finds the unit rule for a NumPy function.

    Returns:
        (input rule, output rule, all_args_have_units), or None if `f` is not a
        NumPy function with a rule. `all_args_have_units` is True for ufuncs, and
        False for other functions, where only the first argument has units.
    """
    # Python's abs follows the same rule as np.abs
    if f is abs:
        f = np.absolute
    name = getattr(f, "__name__", None)
    if isinstance(f, np.ufunc) and name in UFUNC_RULES:
        input_rule, output_rule = UFUNC_RULES[name]
        return input_rule, output_rule, True
    # `getattr(np, name) is f` makes sure f really is the NumPy function, and not
    # some other function that happens to have the same name
    if name in FUNCTION_OUTPUT_RULES and getattr(np, name, None) is f:
        return None, FUNCTION_OUTPUT_RULES[name], False
    return None


def get_numpy_output_units(output_rule, arg_units: list):
    """Works out the units of a NumPy function's result.

    Args:
        output_rule: see the module docstring
        arg_units (list): units of the arguments that carry units, after any input
            conversion. None for arguments whose units are ignored.
    """
    if output_rule == "match_input":
        return arg_units[0]
    if output_rule in OUTPUT_OPERATIONS:
        # get_op_output_unit works on quantities, so we give it dummy ones with the
        # right units (arguments whose units are ignored stay plain numbers)
        dummies = [1 if u is None else ureg.Quantity(1, u) for u in arg_units]
        return ureg.Unit(get_op_output_unit(output_rule, arg_units[0], dummies))
    return ureg.Unit(output_rule)
