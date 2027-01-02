import ast
import builtins
import copy
import functools
import inspect
import itertools
import math
import warnings
import weakref
from collections.abc import Callable
from dataclasses import dataclass
from numbers import Integral, Number, Real
from textwrap import dedent

import numpy as np
import pint
from pint.facets.numpy.numpy_func import HANDLED_FUNCTIONS, HANDLED_UFUNCS
from pint.util import UnitsContainer

from pagos.exceptions import PAGOSUnitError, UnknownGasError
from pagos.numpy_rules import (
    FUNCTION_OUTPUT_RULES,
    OUTPUT_OPERATIONS,
    get_numpy_output_units,
    get_numpy_rule,
)
from pagos.units import gas_names, pQ, ureg


def is_unit_aware(obj) -> bool:
    """Checks whether `obj` is a function decorated with @unit_aware or @unit_lookup
    (its normal-mode or its fast version): these carry their units as attributes
    (see store_units).
    """
    return hasattr(obj, "default_units_in") and hasattr(obj, "units_out")


def get_units(obj, ureg: pint.UnitRegistry, none_when_not_found: bool = False):
    if hasattr(obj, "units"):
        return obj.units
    if none_when_not_found or not isinstance(obj, Number):
        return None
    return ureg.Unit("dimensionless")


def get_units_recursive(
    obj, ureg: pint.UnitRegistry, none_when_not_found: bool = False
):
    """Recursively retrieves the units of a Quantity, or a (nested) iterable of Quantities.
    E.g. `Q -> U`, `[Q, Q] -> [U, U]`, `[Q, [Q, Q]] -> [U, [U, U]]`, etc.

    Args:
        obj (Any): Quantity or iterable to get units of
        ureg (pint.UnitRegistry): UnitRegistry for units
        none_when_not_found (bool, optional): Should no units found result in a `None` return (`True`) or dimensionless `Unit`? Defaults to `False`.
    """
    try:
        if isinstance(obj, dict):
            iterator = iter(obj.values())
        else:
            iterator = iter(obj)
    except TypeError:
        return get_units(obj, ureg, none_when_not_found)

    units = [get_units_recursive(item, ureg, none_when_not_found) for item in iterator]
    if not units:
        return None if none_when_not_found else ureg.Unit("dimensionless")

    return units


def parse_units(
    default_units_in: dict | None, units_out: str | list | None
) -> tuple[dict | None, pint.Unit | list | None]:
    """Turns the unit strings given to a decorator (@unit_aware or @unit_lookup) into
    pint Units.

    Args:
        default_units_in (dict | None): default units of the parameters into the
            decorated function
        units_out: units returned by the decorated function

    Returns:
        tuple: (units of input arguments, units of output)
    """
    if default_units_in is None:
        input_arguments_units = None
    else:
        input_arguments_units = {
            k: None if u is None else ureg.Unit(u) for k, u in default_units_in.items()
        }

    if units_out is None:
        output_units = None
    elif isinstance(units_out, list):
        output_units = [ureg.Unit(u) for u in units_out]
    else:
        output_units = ureg.Unit(units_out)

    return input_arguments_units, output_units


def store_units(func: Callable, input_units: dict | None, output_units):
    """Stores units on a normal-mode or fast version of a decorated function, as the
    attributes `default_units_in` and `units_out`.

    Do not call on original undecorated functions, as multiple decorations would
    overwrite each other.
    """
    func.default_units_in = input_units
    func.units_out = output_units


def specialise_units(units, gas: str | None):
    """Makes generic gas units specific to `gas`, e.g. mol_g/kg -> mol_He/kg. Works on
    a single Unit or a (nested) list of them. If `gas` is None, or there are no units
    (None or UNASSIGNED), `units` is returned unchanged.
    """
    if gas is None or units is None or units is UNASSIGNED:
        return units
    if isinstance(units, list):
        return [specialise_units(u, gas) for u in units]
    if any(name.endswith("_gas") for name, _ in units._units.unit_items()):
        if not is_known_gas(gas):
            raise UnknownGasError(gas, gas_names)
    return ureg.Quantity.change_generic_units_to_specific(units, gas)


def lookup_result_to_magnitudes(value, units: pint.Unit | list, gas: str | None):
    """Converts the result of a @unit_lookup accessor, `value`, to `units` and returns
    its bare magnitude. The accessor runs with pint, so its result should have units:
    a bare number is treated as dimensionless.

    `value` may be a quantity, a plain number (treated as dimensionless), or a list or
    tuple of these. In the list case, `units` must be a list of the same length, and
    each element is converted to the matching units. Generic gas units (e.g. mol_g)
    are made specific to `gas` before converting (e.g. mol_He).
    """
    if isinstance(units, list):
        if len(value) != len(units):
            raise ValueError(
                f"Got {len(value)} values but {len(units)} output units: {value}"
            )
        return [lookup_result_to_magnitudes(v, u, gas) for v, u in zip(value, units)]

    units = specialise_units(units, gas)
    if not hasattr(value, "units"):
        value = ureg.Quantity(value, "dimensionless")
    return value.to(units).magnitude


def convert_and_get_magnitude(
    value,
    units,
    gas: str | None = None,
    name: str | None = None,
    function_name: str | None = None,
):
    """The magnitude of `value` in `units`. A quantity is converted to `units` (generic
    gas units made specific to `gas` first). Anything else, e.g. a bare number, is
    assumed to already be in `units` and is returned unchanged, as is everything when
    `units` is None. `name` is the name of the input and `function_name` the name of
    the function or model it is an input of, for the error message if the units
    cannot be converted.
    """
    if units is None or not hasattr(value, "units"):
        return value
    units = specialise_units(units, gas)
    try:
        return value.to(units).magnitude
    except pint.DimensionalityError:
        raise PAGOSUnitError(
            value.units, units, input_name=name, function_name=function_name
        ) from None


def convert_result(result, units, gas: str | None, function_name: str):
    """The result of a unit-aware function, converted to its declared output `units`
    when the function is called. Used for returned values that the rewriter could not
    convert, because PAGOS ignores their units (None) when the function is rewritten
    (e.g. an argument with None in default_units_in, which lets anything through). A
    quantity is converted; a plain number has no units to convert from, so it raises.
    """
    if not hasattr(result, "units"):
        raise PAGOSUnitError(None, units, output_of=function_name)
    units = specialise_units(units, gas)
    try:
        return result.to(units)
    except pint.DimensionalityError:
        raise PAGOSUnitError(result.units, units, output_of=function_name) from None


def unit_lookup(units_out: str | list):
    """Decorator for accessor functions, which look up unit-laden constants, e.g.
    coefficient tables. Unlike @unit_aware, the function body is NOT rewritten.
    Instead it is run normally (with pint), once per distinct set of arguments.
    The result is converted to `units_out`, stripped to bare magnitudes and cached.

    Every later call with the same arguments is then just a dictionary lookup. This
    is only valid if the arguments are never Monte Carlo draws (e.g. a gas name),
    but this really should never be the case.

    Functions rewritten by @unit_aware may call accessors. The rewriter knows the
    accessor's output units from the register, just as for @unit_aware functions.
    """

    def _unit_lookup(func: Callable):
        # The arguments of a lookup (e.g. a gas name) never have units, hence {}.
        # (The gas argument needs no marker: gas dependence is detected from the
        # parameter name, and the gas is read from the call with signature.bind.)
        input_units, output_units = parse_units({}, units_out)
        signature = inspect.signature(func)

        # fast mode: bare magnitudes, computed once per set of arguments
        @functools.cache
        @functools.wraps(func)
        def lookup(*args, **kwargs):
            gas = signature.bind(*args, **kwargs).arguments.get("gas")
            return lookup_result_to_magnitudes(func(*args, **kwargs), output_units, gas)

        # normal mode: the same values, as quantities
        return add_unit_layer(func, lookup, input_units, output_units)

    return _unit_lookup


def to_quantities(magnitudes, units, gas: str | None):
    """Attaches `units` to bare magnitudes. Lists are handled element by element.
    Generic gas units are made specific to `gas`, if provided. If `units` is None, the
    magnitudes are returned unchanged.

    Args:
        magnitudes: magnitude or (nested) list of magnitudes to which to attach units
        units: corresponding units or (nested) list thereof
        gas (str | None): gas for the case of generic gas unit conversion
    """
    if units is None:
        return magnitudes
    if isinstance(units, list):
        return [to_quantities(m, u, gas) for m, u in zip(magnitudes, units)]
    return pQ(magnitudes, specialise_units(units, gas))


def add_unit_layer(
    func: Callable, fast: Callable, input_units: dict | None, output_units
) -> Callable:
    """Builds the normal-mode version of a decorated function around its fast version.

    The normal-mode function:
        1) converts arguments given as quantities to the declared input units, and
           takes their magnitudes (bare numbers are assumed to already be in the
           declared units),
        2) calls the fast version,
        3) attaches the declared output units to the result. Without declared output
           units (units_out=None), it attaches the units the rewriter found for the
           returned value, if they are known (see find_returned_units); otherwise the
           result is returned as it is.

    The fast version stays available as `.fast`, and the original, undecorated
    function as `.__wrapped__`.
    """
    signature = inspect.signature(func)

    @functools.wraps(func)
    def normal(*args, **kwargs):
        bound = signature.bind(*args, **kwargs)
        gas = bound.arguments.get("gas")
        for name, value in bound.arguments.items():
            units = (input_units or {}).get(name)
            bound.arguments[name] = convert_and_get_magnitude(
                value, units, gas, name, func.__name__
            )
        result = fast(*bound.args, **bound.kwargs)
        # the version of fast that ran (gas-dependent functions: the one for gas).
        # The fast version of a @unit_lookup is not rewritten, so has neither of the
        # attributes below.
        version = fast.specialised[gas] if hasattr(fast, "specialised") else fast
        if output_units is not None and getattr(
            version, "returns_without_units", False
        ):
            return convert_result(result, output_units, gas, func.__name__)
        units = output_units
        if units is None and not hasattr(result, "units"):
            units = getattr(version, "returned_units", None)
        return to_quantities(result, units, gas)

    normal.__doc__ = add_units_to_docstring(func.__doc__, input_units, output_units)
    normal.fast = fast
    # both versions carry the units, so that the rewriter finds them whichever
    # version another function calls
    store_units(normal, input_units, output_units)
    store_units(fast, input_units, output_units)
    return normal


def format_units(units) -> str:
    """Writes units as text using Pint's pretty formatter, including lists
    of units."""
    if units is None:
        return "ignored (None)"
    if isinstance(units, list):
        return "[" + ", ".join(format_units(u) for u in units) + "]"
    # ~P is pint's short "pretty" format; it writes dimensionless as ""
    return f"{units:~P}" or "dimensionless"


def add_units_to_docstring(doc: str | None, input_units: dict | None, output_units):
    """Adds a "## Units" section, with the default input units and the output units,
    to a docstring. It goes before the "Args:" section, or at the end if there is
    none.

    Docstrings that already have a hand-written "## Units" section are left as they
    are: IDEs show the docstring from the source code (they do not run the
    decorator), so the built-in functions document their units by hand.
    """
    if doc is not None and "## Units" in doc:
        return doc

    # arguments whose units are ignored (None, e.g. the gas) are left out
    units_in = ", ".join(
        f"`{name}`:{format_units(u)}"
        for name, u in (input_units or {}).items()
        if u is not None
    )
    lines = ["## Units"]
    if units_in:
        lines.append(f"    **default units in** — {units_in}")
    lines.append(f"    **default units out** — {format_units(output_units)}")
    section = "\n".join(lines)

    # cleandoc removes the indentation the docstring has in the source code
    doc = inspect.cleandoc(doc or "")
    if "\nArgs:" in doc:
        before, after = doc.split("\nArgs:", 1)
        return f"{before.rstrip()}\n\n{section}\n\nArgs:{after}"
    return f"{doc}\n\n{section}".strip()


DEFAULT_SHARE = ("samples",)
# how each axis that a factor can be shared by may be written
SHARE_AXES = {
    "s": "samples",
    "samples": "samples",
    "t": "tracers",
    "tracers": "tracers",
}


def parse_share(share) -> tuple:
    """The axes that one mc() factor is shared by, from any way of writing them, as a
    sorted tuple of "samples" and/or "tracers":
    - ("samples",), ("s",), "s" (or "samples")
    - ("tracers",), ("t",), "t" (or "tracers")
    - ("samples", "tracers"), ("s", "t"), ("t", "s"), "st", "ts", "both"
    - () or None: shared by nothing, a factor for every sample and tracer
    """
    if share is None:
        return ()
    if share == "both":
        return ("samples", "tracers")
    if isinstance(share, str):
        # a whole name ("samples", also ("samples") without its comma) or letters ("st")
        share = (share,) if share in SHARE_AXES else tuple(share)
    try:
        return tuple(sorted({SHARE_AXES[axis] for axis in share}))
    except (KeyError, TypeError):
        raise ValueError(
            f"share={share!r} is not understood: write the axes one factor is shared "
            'by, "samples" ("s") and/or "tracers" ("t"), e.g. share=("samples",), '
            'share="t" or share="both"; share=() or None shares it by nothing.'
        ) from None


def mc(
    relative_error: float,
    *,
    share: str | tuple = DEFAULT_SHARE,
    group: str | int | None = None,
):
    """Marks a source of uncertainty in a @unit_aware function, for Monte Carlo. In
    each MC draw, `mc(0.05)(x)` multiplies `x` by a factor drawn from a normal
    distribution with mean 1 and standard deviation 0.05. Without MC, `x` is unchanged.

    `share` gives what one factor is shared by in a Monte Carlo fit (fit_dataframe):
    all "samples" and/or all "tracers" of a draw. By default, ("samples",), each draw
    has one factor for all samples, and an independent one for each tracer (e.g. an
    error in a literature value, measured separately for each gas). Short forms: "s",
    "t", "st" or "both" (shared by everything in a draw), and () or None for shared by
    nothing. See parse_share.

    `group` is a name for mc() calls that vary together: in each draw, all calls of the
    same group get the same random deviation, scaled by their relative errors. Without
    a group, every mc() varies independently, and so does each place where a function
    that contains it is called.

    At runtime this does nothing (it returns `x`): the rewriter replaces the call with
    a multiplication by a factor that is passed in (see find_mc_sites). The relative
    error, `share` and `group` must be known when the function is decorated: literals
    or global constants.
    """
    return lambda x: x


def fixmc(
    relative_error: float,
    *,
    share: str | tuple = DEFAULT_SHARE,
    group: str | int | None = None,
):
    """Like `mc`, but also blocks any Monte Carlo variation inside `x` (from mc()
    calls and from called functions), so that `x` varies only by this relative
    error. `fixmc(0)(x)` evaluates `x` without any Monte Carlo variation.
    """
    return lambda x: x


def is_mc_call(node: ast.AST, globs: dict) -> bool:
    """Whether `node` is `mc(r)(x)` or `fixmc(r)(x)`, however mc is named (an alias,
    module.mc, ...)"""
    if not (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Call)
        and isinstance(node.func.func, (ast.Name, ast.Attribute))
    ):
        return False
    try:
        called = eval(ast.unparse(node.func.func), globs)
    except (NameError, AttributeError):  # e.g. a local name, which cannot be mc
        return False
    return called is mc or called is fixmc


@dataclass
class MCSites:
    """The Monte Carlo sources of uncertainty of a function, from find_mc_sites.
    Positions are (line, column) in the function's source; they identify a call
    again in each (per-gas) rewrite of the source."""

    # {position of an mc()/fixmc() call in the function: name of its factor}
    own: dict
    # {position of a call to a function with sources: {its name: our name}}
    calls: dict
    # {name: relative error}, for all sources: own and from called functions
    errors: dict
    # {name: where the source is, and through which calls it arrives}
    descriptions: dict
    # {name: why}, for sources whose one factor is used several times in one
    # evaluation (e.g. in a loop): a structural correlation
    shared: dict
    # {name: what one factor is shared by in an MC fit, e.g. ("samples",)}, for all
    # sources (see parse_share)
    share: dict
    # {name: the group it varies with}, for sources in a group. The key is ("user", x)
    # for mc(..., group=x), and otherwise made by PAGOS (see group_calls)
    groups: dict
    # {name: the mc() call it belongs to, and the calls it arrives through}
    paths: dict


def repeated_nodes(func: Callable, fdef: ast.FunctionDef) -> dict:
    """The nodes of `fdef` that a loop or comprehension evaluates more than once.

    Returns:
        dict: {id(node): where that loop is}
    """
    repeated = {}
    for loop in ast.walk(fdef):
        if isinstance(loop, (ast.For, ast.AsyncFor)):
            parts = loop.body  # not loop.iter, which is evaluated once
        elif isinstance(loop, ast.While):
            parts = [loop.test, *loop.body]
        elif isinstance(
            loop, (ast.ListComp, ast.SetComp, ast.GeneratorExp, ast.DictComp)
        ):
            results = (
                [loop.key, loop.value] if isinstance(loop, ast.DictComp) else [loop.elt]
            )
            # everything but the first iterable, which is evaluated once
            parts = results + [
                part
                for i, generator in enumerate(loop.generators)
                for part in (*generator.ifs, *([generator.iter] if i else []))
            ]
        else:
            continue
        kind = (
            "loop"
            if isinstance(loop, (ast.For, ast.AsyncFor, ast.While))
            else "comprehension"
        )
        line = func.__code__.co_firstlineno + loop.lineno - 1
        for part in parts:
            for node in ast.walk(part):
                # nested loops: keep the outermost, found first by ast.walk
                repeated.setdefault(id(node), f"the {kind} on line {line}")
    return repeated


def abbreviate(text: str, length: int = 3) -> str:
    """e.g. calc_Ceq(gas, T, S, p) -> cal..."""
    return text if len(text) <= length else text[:length] + "..."


def is_known_gas(gas: str) -> bool:
    # Looks for the gas's units in ureg: a user may have defined them there, without
    # add_gas. (isidentifier: Pint would read "mole_CFC-12" as a subtraction)
    mole = f"mole_{gas}"
    return mole.isidentifier() and mole in ureg


# the gas of a call, if it is only known when the function runs (e.g. a loop variable)
UNKNOWN_GAS = object()


def find_gas_in_source(node: ast.Call, called, gas, namespace: dict, local_names: set):
    """The gas that the unit-aware function `called` is called with in `node`, in the
    source of a function that runs for `gas` (None: not known yet, or no gas)."""
    parameters = list(inspect.signature(called).parameters)
    given = dict(zip(parameters, node.args))
    given |= {keyword.arg: keyword.value for keyword in node.keywords}
    arg = given.get("gas")
    if arg is None or (isinstance(arg, ast.Name) and arg.id == "gas"):
        return gas
    if isinstance(arg, ast.Constant):
        return arg.value
    if not any(isinstance(n, ast.Name) and n.id in local_names for n in ast.walk(arg)):
        try:
            return eval(ast.unparse(arg), namespace)
        except Exception:  # noqa: BLE001 (any failure means: not known)
            pass
    return UNKNOWN_GAS


def find_called_mc_sites(
    node: ast.Call, func: Callable, namespace: dict, local_names: set, gas: str | None
):
    """If `node` calls a function that has Monte Carlo sources (a @unit_aware
    function, or its .fast), returns its MCSites, for the gas it is called with; else
    None. The function can be looked up by gas, e.g. SOLUBILITY[gas].Cstar(...), if
    `gas` is known.

    Raises NameError if the called name is a global that does not exist yet: a called
    function must be decorated before the functions that call it, so that its
    sources are known.
    """
    root = node.func
    # strip back subscripts/attributes (e.g. X[g].y -> X[g] -> X)
    while isinstance(root, (ast.Attribute, ast.Subscript)):
        root = root.value
    if not isinstance(root, ast.Name):
        return None
    if gas is not None:
        namespace, local_names = namespace | {"gas": gas}, local_names - {"gas"}
    names = {n.id for n in ast.walk(node.func) if isinstance(n, ast.Name)}
    if names & local_names:
        return None
    try:
        called = eval(ast.unparse(node.func), namespace)
    except NameError as e:
        if hasattr(builtins, root.id):
            return None
        raise NameError(
            f"{func.__name__} calls `{ast.unparse(node.func)}`, which is not defined yet. "
            f"Define it above {func.__name__}: a function must be decorated before the "
            "functions that call it, so that its Monte Carlo sources are known."
        ) from e
    # no such attribute, or no function for this gas: calling it raises the error
    except Exception:  # noqa: BLE001
        return None
    fast = getattr(called, "fast", called)
    if not hasattr(fast, "mc_sites_of"):
        return None

    gas_of_call = None
    if "gas" in inspect.signature(called).parameters:
        gas_of_call = find_gas_in_source(node, called, gas, namespace, local_names)
    if gas_of_call is UNKNOWN_GAS:
        gas_of_call = None
        n_known = len(fast.mc_sites_of().errors)
        ignored = [g for g in gas_names if len(fast.mc_sites_of(g).errors) > n_known]
        if ignored:
            warnings.warn(
                f"{func.__name__} calls `{ast.unparse(node)}` for a gas that is only "
                f"known when it runs. Monte Carlo ignores the mc() in the equations of "
                f"{', '.join(ignored)} there. Write the gas in the call to include it.",
                stacklevel=2,
            )
    elif (
        isinstance(gas_of_call, str)
        and "gas" not in inspect.signature(func).parameters
        and not is_known_gas(gas_of_call)
    ):
        # this function is only searched once, now
        raise UnknownGasError(gas_of_call, gas_names)
    sites = fast.mc_sites_of(gas_of_call)
    return sites if sites.errors else None


def find_mc_sites(
    func: Callable,
    source_ast: ast.Module,
    gas: str | None = None,
    base: MCSites | None = None,
    group_calls: bool = False,
) -> MCSites:
    """Finds the Monte Carlo sources of uncertainty of `func`, and names them `_mc_0`,
    `_mc_1`, ... in source order. They are
    - its own calls `mc(r)(x)` and `fixmc(r)(x)`, and
    - for each call to a function that has MC sources, all of that function's sources.
      Each call gets its own names, so that its draws are independent.
    `fixmc` blocks all MC sources within it, so these are discarded.
    A source evaluated several times in one evaluation (in a loop or comprehension)
    has one factor for all of them: it is marked as shared (a structural correlation).

    When a gas-dependent `func` is decorated, the gas it will run for is not known (`gas` is None), so
    the sources in the equations of a gas cannot be found. They are found when the
    function is first used for that gas: `base` then holds the sources that were found
    before, which keep their names.

    With `group_calls`, all calls of the same function in `func` get the same factors,
    e.g. for a numerical derivative: one group for each source of the called function.
    """
    namespace = func.__globals__ | inspect.getclosurevars(func).nonlocals
    fdef = source_ast.body[0]
    # collect local variables of the function (incl. arguments)
    local_names = {a.arg for a in ast.walk(fdef.args) if isinstance(a, ast.arg)} | {
        n.id
        for n in ast.walk(fdef)
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
    }

    # everything inside fixmc(r)(...) is blocked
    blocked = set()
    for node in ast.walk(source_ast):
        if (
            is_mc_call(node, namespace)  # is either mc(...)(...) or fixmc(...)(...)
            and node.args  # and arguments are present
            and eval(ast.unparse(node.func.func), namespace) is fixmc  # noqa and it's actually fixmc
        ):
            blocked.update(id(n) for n in ast.walk(node.args[0]))

    # the calls that are MC sources, or bring MC sources with them, in source order
    entries = []  # (node, None) for own mc() calls; (node, sites of callee) for calls
    for node in ast.walk(source_ast):
        if not isinstance(node, ast.Call) or id(node) in blocked:
            continue
        if is_mc_call(node, namespace):
            entries.append((node, None))
        elif (
            callee := find_called_mc_sites(node, func, namespace, local_names, gas)
        ) is not None:
            entries.append((node, callee))
    entries.sort(key=lambda entry: (entry[0].lineno, entry[0].col_offset))

    # one factor used for every pass of a loop: a structural correlation
    repeated = repeated_nodes(func, fdef)

    sites = MCSites({}, {}, {}, {}, {}, {}, {}, {})
    new_names = (f"_mc_{i}" for i in itertools.count(len(base.errors) if base else 0))
    for node, callee in entries:
        position = (node.lineno, node.col_offset)
        line = func.__code__.co_firstlineno + node.lineno - 1
        if callee is None:
            keywords = [k.arg for k in node.func.keywords]
            if (
                len(node.func.args) != 1
                or len(node.args) != 1
                or not set(keywords) <= {"share", "group"}
            ):
                raise ValueError(
                    f"{func.__name__}: write Monte Carlo as mc(relative_error)(value) "
                    "or mc(relative_error, share=..., group=...)(value), not "
                    f"`{ast.unparse(node)}`."
                )
            try:
                error = float(eval(ast.unparse(node.func.args[0]), namespace))
            except Exception as e:
                raise ValueError(
                    f"{func.__name__}: the relative error in `{ast.unparse(node)}` "
                    "must be a number or a global constant."
                ) from e
            written = {}
            for keyword in node.func.keywords:
                try:
                    written[keyword.arg] = eval(ast.unparse(keyword.value), namespace)
                except Exception as e:
                    raise ValueError(
                        f"{func.__name__}: the {keyword.arg} in `{ast.unparse(node)}` "
                        "must be written out or a global constant."
                    ) from e
            share = parse_share(written.get("share", DEFAULT_SHARE))
            group = written.get("group")
            if group is not None and type(group) not in (str, int):
                raise ValueError(
                    f"{func.__name__}: the group in `{ast.unparse(node)}` must be a "
                    "name or a whole number."
                )
            name = base.own[position] if base else next(new_names)
            if group is not None:
                sites.groups[name] = ("user", group)
            sites.paths[name] = (func.__module__, func.__qualname__, position)
            sites.own[position] = name
            sites.errors[name] = error
            sites.share[name] = share
            # e.g. mc(0.01)(cal...) on line 11
            sites.descriptions[name] = (
                f"{ast.unparse(node.func)}({abbreviate(ast.unparse(node.args[0]))}) on line {line}"
            )
            if id(node) in repeated:
                sites.shared[name] = (
                    f"one factor for all passes of {repeated[id(node)]}"
                )
        else:
            sites.calls[position] = {}
            # e.g. g(...) on line 14
            where = f" ← {ast.unparse(node.func)}(...) on line {line}"
            if any(isinstance(n, ast.Subscript) for n in ast.walk(node.func)):
                where = ""  # looked up by gas, e.g. SOLUBILITY[gas].Cstar(...)
            known = base.calls.get(position, {}) if base else {}
            for callee_name, error in callee.errors.items():
                name = known.get(callee_name) or next(new_names)
                sites.calls[position][callee_name] = name
                sites.errors[name] = error
                sites.share[name] = callee.share[callee_name]
                sites.paths[name] = (position, callee.paths[callee_name])
                group = callee.groups.get(callee_name)
                if group is not None and group[0] == "user":
                    sites.groups[name] = group
                elif group_calls:
                    group = group or callee.paths[callee_name]
                    sites.groups[name] = ("calls", func.__qualname__, group)
                elif group is not None:
                    # PAGOS's own groups end with the call: another call is independent
                    sites.groups[name] = (position, group)
                sites.descriptions[name] = callee.descriptions[callee_name] + where
                if id(node) in repeated:
                    sites.shared[name] = (
                        f"one factor for all passes of {repeated[id(node)]}"
                    )
                elif callee_name in callee.shared:
                    sites.shared[name] = callee.shared[callee_name]
    return sites


def rewrite_function(
    func: Callable,
    source_ast: ast.Module,
    gas: str | None,
    input_units: dict | None,
    output_units,
    mc_sites: MCSites,
    debug: bool = False,
) -> Callable:
    """Rewrites `func` so that all unit conversions are inlined as plain arithmetic,
    and returns the resulting (fast) function.

    Args:
        func (Callable): the original function
        source_ast (ast.Module): AST of the original function's source. It is copied,
            not modified, so it can be reused for each gas.
        gas (str | None): for gas-dependent functions, the gas this version is
            specialised for. The `gas` argument is then replaced by this constant, and
            generic gas units (e.g. mol_g) become specific (e.g. mol_He).
        input_units (dict | None): default units of the parameters of `func`
        output_units: units that `func` returns
        mc_sites (MCSites): the Monte Carlo sources of `func`, from find_mc_sites
        debug (bool): print the cycle count, and the code of the tree on changes
    """
    _ast = copy.deepcopy(source_ast)

    # Type annotations do not affect the calculation, so they are removed before
    # rewriting (otherwise e.g. `T: float | PAGOSQuantity` would be evaluated)
    _ast = RemoveAnnotations().visit(_ast)

    # Decorators are removed: otherwise exec (below) would run @unit_aware again on the
    # rewritten function. Clearing the list works however the decorator is written
    # (@unit_aware, @core.unit_aware, an alias, ...).
    _ast.body[0].decorator_list = []

    # Each Monte Carlo call mc(r)(x) becomes x * _mc_i (see UnitAssignmentVisitor.
    # visit_Call), where _mc_i is a new keyword-only parameter. Its default, 1, means
    # no MC. It is dimensionless, so it is given to the visitor as an input with units.
    for name in mc_sites.errors:
        _ast.body[0].args.kwonlyargs.append(ast.arg(arg=name))
        _ast.body[0].args.kw_defaults.append(ast.Constant(1.0))
    if mc_sites.errors:
        dimensionless = ureg.Unit("dimensionless")
        input_units = (input_units or {}) | {
            name: dimensionless for name in mc_sites.errors
        }

    # Find the instances of when the function makes an assignment
    # from an external scope. These have to be artificially run
    # here so that the units associated with them can be recorded.
    # Also assigns units to function argument-related nodes.
    _init_load_visitor = InitialLoadVisitor(func)
    _ast = ast.fix_missing_locations(_init_load_visitor.visit(_ast))

    # Now these external assignments are unit-laden, we send a visitor
    # around the AST again, setting these units on any loading nodes
    # that access them.
    # Surgery is performed on nodes where unit conversions would occur.
    # Repeat until there are no more conversions.
    _unit_assignment_visitor = UnitAssignmentVisitor(
        func,
        input_units,
        output_units,
        mc_sites,
        locals=_init_load_visitor.local_variables,
        debug=debug,
        gas=gas,
    )
    c = 0
    while True:
        if debug:
            print("cycle", c)
        _unit_assignment_visitor.convertlock = set()
        _unit_assignment_visitor.did_anything_change = False
        try:
            _ast = ast.fix_missing_locations(_unit_assignment_visitor.visit(_ast))
        except PAGOSUnitError as error:
            # Say where in the user's function the error is, and leave out the
            # frames of the visitor (kept when debugging PAGOS itself)
            error.locate(func, dedent(inspect.getsource(func)))
            if debug:
                raise
            raise error.with_traceback(None) from None
        if not _unit_assignment_visitor.did_anything_change:
            break
        c += 1

    # With the units final, refuse what Pint refuses (e.g. degC * kg/m^3/K)
    for node in ast.walk(_ast):
        if isinstance(node, ast.BinOp):
            try:
                check_offset_calculus(node)
            except pint.OffsetUnitCalculusError as error:
                line = func.__code__.co_firstlineno + node.lineno - 1
                error.add_note(
                    f"--- offense found when attempting {ast.unparse(node)}\n"
                    f'  in {func.__name__}, "{func.__code__.co_filename}", line {line}'
                )
                raise error.with_traceback(None) from None

    # Define the rewritten function. It uses the original function's module globals,
    # so it sees the same constants and functions as the original. It is defined into
    # a separate dictionary, so that it does not overwrite anything in the module
    # (several gas-specific versions of one function can exist side by side).
    # The tree is compiled directly (not unparsed into text) with the line numbers of
    # the original file, so that an error while it runs points to the user's code.
    ast.increment_lineno(_ast, func.__code__.co_firstlineno - 1)
    # The columns are shifted back by the indent that dedent removed before parsing
    # (functions defined inside other functions or classes), for the same reason.
    source = inspect.getsource(func)
    indent = len(source.splitlines()[0]) - len(dedent(source).splitlines()[0])
    if indent:
        for node in ast.walk(_ast):
            if hasattr(node, "col_offset"):
                node.col_offset += indent
                if node.end_col_offset is not None:
                    node.end_col_offset += indent
    defined = {}
    exec(
        compile(_ast, func.__code__.co_filename, "exec"),
        func.__globals__,
        defined,
    )
    new_func = defined[func.__name__]
    new_func.ast = _ast
    # for units_out=None: the normal version gives the result these units
    new_func.returned_units = find_returned_units(_ast)
    # returned values whose units PAGOS ignores (None) are converted to units_out by
    # the normal version, when the function is called (see visit_Return)
    new_func.returns_without_units = any(
        isinstance(node, ast.Return)
        and node.value is not None
        and getattr(node.value, "units", UNASSIGNED) is None
        for node in ast.walk(_ast)
    )
    return new_func


def find_returned_units(tree: ast.AST):
    """The units of the values returned in `tree`, as the rewriter found them, if
    they are known and every return statement agrees. Otherwise None.
    """

    def known(units) -> bool:
        if isinstance(units, (list, tuple)):
            return all(known(u) for u in units)
        return units is not None and units is not UNASSIGNED

    found = [
        getattr(node.value, "units", None)
        for node in ast.walk(tree)
        if isinstance(node, ast.Return)
    ]
    if found and all(known(u) and u == found[0] for u in found):
        return found[0]
    return None


def check_units_in_keys(func: Callable, input_units: dict | None):
    """Raises a ValueError if `input_units` (from default_units_in) has a key that is
    not a parameter of `func`, e.g. a misspelt or renamed parameter. Such a key would
    otherwise be ignored, and its parameter left without units.
    """
    parameters = inspect.signature(func).parameters
    unknown = [k for k in (input_units or {}) if k not in parameters]
    if not unknown:
        return
    without_units = [p for p in parameters if p not in input_units]
    hint = (
        f" Parameters without units: {', '.join(without_units)}."
        if without_units
        else ""
    )
    raise ValueError(
        f"{func.__name__}: default_units_in has units for {', '.join(unknown)}, which "
        f"{'is not a parameter' if len(unknown) == 1 else 'are not parameters'} of "
        f"{func.__name__}({', '.join(parameters)}).{hint}"
    )


# the gas-dependent functions: their versions for each gas are kept, see unit_aware
GAS_DEPENDENT_FUNCTIONS = weakref.WeakSet()


def forget_versions_per_gas():
    """For when a gas is added: a function that was already used may call the equations
    of the new gas, so it is rewritten the next time it is used."""
    for fast in GAS_DEPENDENT_FUNCTIONS:
        fast.specialised.clear()
        fast.mc_sites_per_gas.clear()


def unit_aware(
    default_units_in: dict | None,
    units_out: str | None,
    debug=False,
    group_calls: bool = False,
):
    """Decorator for unit-aware functions. The incoming arguments are forcibly
    converted to `default_units_in` and the output is converted to `units_out`.

    With `group_calls=True`, in Monte Carlo, all calls of the same function inside this
    one get the same random numbers, e.g. for a numerical derivative.
    """

    def _unit_aware(func: Callable):
        input_units, output_units = parse_units(default_units_in, units_out)

        # A lambda cannot be rewritten: its source is the whole line it is on (e.g.
        # `model = lambda gas, T: ...`), not a function definition of its own.
        if func.__name__ == "<lambda>":
            raise TypeError(
                "PAGOS cannot use a lambda as a unit-aware or model function. "
                "Define it with `def` instead, e.g.\n"
                "    def my_model(gas, T):\n"
                "        return ..."
            )

        check_units_in_keys(func, input_units)

        # get AST of func (dedent used so that functions defined inside other
        # functions do not have invalid whitespace at the beginning)
        source_ast = ast.parse(dedent(inspect.getsource(func)))

        # A function is gas-dependent if it has a parameter called `gas`
        is_gas_dependent = "gas" in inspect.signature(func).parameters

        # The Monte Carlo calls are found now, so that every (per-gas) rewrite gives
        # them the same names. Those in the equations of a gas are only found when the
        # function is first used for that gas, and get names of their own.
        mc_sites = find_mc_sites(func, source_ast, group_calls=group_calls)
        mc_sites_per_gas = {}

        def mc_sites_of(gas: str | None = None) -> MCSites:
            if gas is None or not is_gas_dependent:
                return mc_sites
            if gas not in mc_sites_per_gas:
                mc_sites_per_gas[gas] = find_mc_sites(
                    func, source_ast, gas, mc_sites, group_calls
                )
            return mc_sites_per_gas[gas]

        # Functions that do not depend on the gas are rewritten once, right now
        if not is_gas_dependent:
            fast = rewrite_function(
                func, source_ast, None, input_units, output_units, mc_sites, debug
            )

        # Gas-dependent functions are rewritten once per gas, the first time they are
        # called with that gas. The rewritten versions are stored in `specialised`.
        else:
            specialised = {}
            # position of the gas among the parameters, to find it in a call
            gas_position = list(inspect.signature(func).parameters).index("gas")

            @functools.wraps(func)
            def dispatch(*args, **kwargs):
                gas = kwargs["gas"] if "gas" in kwargs else args[gas_position]
                if gas not in specialised:
                    specialised[gas] = rewrite_function(
                        func,
                        source_ast,
                        gas,
                        input_units,
                        output_units,
                        mc_sites_of(gas),
                        debug,
                    )
                return specialised[gas](*args, **kwargs)

            dispatch.specialised = specialised
            dispatch.mc_sites_per_gas = mc_sites_per_gas
            GAS_DEPENDENT_FUNCTIONS.add(dispatch)
            fast = dispatch

        # The sources of uncertainty, {name of the factor: relative error}, and where
        # each comes from, for callers that draw the factors (e.g. TracerModel) and
        # for the user. Only the fast version takes
        # factors: normal mode always gives the same result (all factors 1).
        # mc_sites_of(gas) also has the sources in the equations of that gas.
        fast.mc_sites_of = mc_sites_of
        fast.mc_sites = mc_sites.errors
        fast.mc_descriptions = mc_sites.descriptions
        fast.mc_shared = mc_sites.shared
        fast.mc_share = mc_sites.share

        # normal mode (quantities in and out) around the fast version
        return add_unit_layer(func, fast, input_units, output_units)

    return _unit_aware


# sentinel object for unassigned units on nodes
UNASSIGNED = object()


def is_0_or_nan_literal(node: ast.AST) -> bool:
    """Checks whether a node is a literal zero or NaN, e.g. the 0 in `a + 0`, or
    `np.nan` once it has been inlined as a constant (see inline_static_global).

    As in Pint, a bare zero or NaN is valid in any units: it simply takes the units
    of whatever it is combined with (in `T + 0`, the 0 is 0 degC if T is in degC).
    A zero that has units of its own, e.g. pQ(0, "degC") once inlined, is not bare:
    it keeps its units (T - pQ(0, "degC") is in delta_degC, as in Pint).
    """
    if not (
        isinstance(node, ast.Constant)
        and isinstance(node.value, Real)
        and not isinstance(node.value, bool)
    ):
        return False
    units = getattr(node, "units", UNASSIGNED)
    if units is not UNASSIGNED and units != ureg.Unit("dimensionless"):
        return False
    return node.value == 0 or math.isnan(node.value)


def units_of_temperature_sum(
    ua: pint.Unit, ub: pint.Unit, op: ast.operator
) -> pint.Unit:
    """The units of a + b or a - b where a and b are both temperatures, as Pint gives
    them, e.g. degC for degC + delta_degC, or delta_degC for degC - degC.

    Raises Pint's OffsetUnitCalculusError where Pint finds the operation ambiguous,
    e.g. degC + degC or K + degC.

    Anything else gives u_a. (Compound units with an offset, e.g. degC * kg/m^3/K,
    never reach a sum in a finished rewrite: see check_offset_calculus.)
    """
    temperature = ureg.Unit("K").dimensionality
    if ua.dimensionality != temperature or ub.dimensionality != temperature:
        return ua
    a = ureg.Quantity(1, ua)
    b = ureg.Quantity(1, ub)
    result = a + b if isinstance(op, ast.Add) else a - b
    return result.units


def difference_units(u: pint.Unit) -> pint.Unit:
    """The units of a difference of two values in u, as Pint gives them: the delta
    unit of a temperature with an offset (degC -> delta_degC), otherwise u itself
    (K -> K, delta_degC -> delta_degC, kg -> kg).
    """
    return (ureg.Quantity(0, u) - ureg.Quantity(0, u)).units


def is_temperature_difference(u: pint.Unit) -> bool:
    """Whether u is a delta unit of temperature, e.g. delta_degC. K is not: as in
    Pint, a value in K is an absolute temperature (3 degC - 2 K = 274.15 delta_degC).
    """
    return u.dimensionality == ureg.Unit("K").dimensionality and str(u).startswith(
        "delta_"
    )


def check_offset_calculus(node: ast.BinOp):
    """Raises Pint's OffsetUnitCalculusError if Pint would refuse this a * b, a / b
    or a ** b with the units of a and b, e.g. degC * kg/m^3/K, 2 * degC or degC ** 2.

    The rewritten function must refuse exactly what Pint refuses, so that a function
    behaves the same with and without @unit_aware. This is checked once the units of
    every node are final (see rewrite_function): while they are being worked out, a
    variable may still have the units of an earlier assignment.
    """
    if not isinstance(node.op, (ast.Mult, ast.Div, ast.FloorDiv, ast.Pow)):
        return
    if getattr(node, "is_offset_conversion", False):
        # the scaling in PAGOS's own degC -> K conversion, T * cfactor + offset (see
        # convert_node_units): Pint's .to() is allowed this, and so is PAGOS
        return
    ua, ub = node.left.units, node.right.units
    if not (hasattr(ua, "dimensionality") and hasattr(ub, "dimensionality")):
        return  # units not known (yet) or ignored (None), or several (e.g. a tuple)
    a = ureg.Quantity(1, ua)
    if isinstance(node.op, ast.Pow):
        if a.dimensionless:
            return
        # the exponent of a base with units is a constant (see visit_BinOp)
        a ** eval(ast.unparse(node.right))
    elif isinstance(node.op, ast.Mult):
        a * ureg.Quantity(1, ub)
    else:
        a / ureg.Quantity(1, ub)


class RemoveAnnotations(ast.NodeTransformer):
    """Removes type annotations from a function's AST:
    `def f(T: float) -> float:`  ->  `def f(T):`
    `x: float = a * b`           ->  `x = a * b`
    `x: float`                   ->  `pass`
    """

    def visit_arg(self, node: ast.arg):
        node.annotation = None
        return node

    def visit_FunctionDef(self, node: ast.FunctionDef):
        node.returns = None
        return self.generic_visit(node)

    def visit_AnnAssign(self, node: ast.AnnAssign):
        # a declaration without a value does nothing at runtime, but cannot simply
        # be deleted, as it may be the only statement in a block
        if node.value is None:
            return ast.copy_location(ast.Pass(), node)
        return ast.copy_location(
            ast.Assign(targets=[node.target], value=node.value), node
        )


class InitialLoadVisitor(ast.NodeTransformer):
    """
    Visits AST and sets every node's units to UNASSIGNED.
    """

    def __init__(self, func: Callable):
        self.func = func
        self.local_variables = {}
        super().__init__()

    def visit(self, node):
        # by default, all nodes begin with UNASSIGNED sentinel value for units
        node.units = UNASSIGNED
        return super().visit(node)


class UnitAssignmentVisitor(ast.NodeTransformer):
    """Visits the AST and deals with units, be it through loading unit-laden
    quantities or through arithmetic.

    There are four main ways units can be loaded:
    ```
    1) Name -> Load

    2) Subscript -> Name     -> Load
                 -> Constant
                 -> Load

    3) Attribute -> Name -> Load
                 -> Load

    4) Call -> Name       -> Load
            -> arg node 1
                ...
            -> arg node n
    ```
    These cases are all detailed in the comments of the visit_ methods.
    """

    def __init__(
        self,
        func: Callable,
        input_units: dict | None,
        output_units,
        mc_sites: MCSites,
        locals: dict,
        debug: bool,
        gas: str | None,
    ):
        self.func = func

        # the units of this decoration of func (not stored on func itself, which is
        # shared by every decoration of it)
        self.input_units = input_units
        self.output_units = output_units

        # the Monte Carlo calls in func, {(line, column): (name, relative error)}
        self.mc_sites = mc_sites

        # the gas this version of the function is specialised for (None if the
        # function is not gas-dependent)
        self.gas = gas

        # boolean which triggers a new visitation cycle if set to true
        self.did_anything_change = False

        # boolean which causes debug printing
        self.debug = debug

        # this is a set of variables which are not allowed to be changed in the AST. Variables
        # are added whenever an Assign statement would change the units of a node. This means
        # that we MIGHT be re-assigning a variable (e.g. `v = ...` inside a function, where v
        # was already an argument to the function), so we need to wait 1 more cycle before
        # prematurely converting units (other references to v will need the newly acquired units
        # from the internal assignment, not those from the function argument's units!).
        self.convertlock = set()

        # When we visit an Assign node in the tree, the relevant variables are placed here. This
        # prevents unit transformations INSIDE re-assignment statements - they should only happen
        # after the re-assignment has been performed.
        self.assigning = []

        # A dictionary of purely local variables (those which only exist inside function scope)
        # and their units
        self.local_variables = locals

        super().__init__()

    def something_changed(self, display=None):
        self.did_anything_change = True

        if display is not None:
            self._print_whole_tree(display)

    def convert_node_units(self, node: ast.AST, to_units: pint.Unit) -> ast.AST:
        # this takes in a node and returns a node that has been converted to the target units
        # the converted node will normally be a BinOp, multiplying or adding a conversion factor
        if node.units is UNASSIGNED or to_units is UNASSIGNED:
            return node

        # A literal zero or NaN is valid in any units (see is_0_or_nan_literal): it
        # simply takes the target units, without any conversion.
        if is_0_or_nan_literal(node):
            node.units = to_units
            return node

        # A value whose units PAGOS ignores (None, e.g. an argument whose
        # default_units_in entry is None) cannot be converted: its units, if it has
        # any, are only known when the function is called, but the conversion has to
        # be written into the code now.
        if node.units is None:
            raise PAGOSUnitError(None, to_units, node=node)

        node_units = node.units

        # as PAGOSQuantity.to(): generic target units (e.g. ccSTP_g) take the gas of
        # the units being converted from (e.g. mol_He -> ccSTP_He)
        if node_units.gas not in (None, "multiple"):
            to_units = specialise_units(to_units, node_units.gas)

        from_units_container: UnitsContainer = node_units._units
        to_units_container: UnitsContainer = to_units._units

        cfactor = ureg._get_conversion_factor(from_units_container, to_units_container)
        if isinstance(cfactor, pint.DimensionalityError):
            raise PAGOSUnitError(node_units, to_units, node=node)

        # Units with an offset (e.g. degC -> K, degC -> degF) are converted as
        # x * cfactor + offset. Pint refuses offset units within compound units
        # (degC/s -> degF/min), and so does PAGOS.
        try:
            offset = ureg.convert(0, node_units, to_units)
        except pint.DimensionalityError:
            raise PAGOSUnitError(node_units, to_units, node=node)
        if offset != 0:
            scaled = node
            if cfactor != 1:
                scale_node = ast.Constant(cfactor)
                scale_node.units = to_units / node_units
                scaled = ast.BinOp(left=node, op=ast.Mult(), right=scale_node)
                scaled.op.units = UNASSIGNED
                scaled.units = to_units
                scaled.is_offset_conversion = True
                scaled.parent = node.parent
                scale_node.parent = scaled
                node.parent = scaled
            offset_node = ast.Constant(offset)
            offset_node.units = to_units
            conversion_node = ast.BinOp(left=scaled, op=ast.Add(), right=offset_node)
            conversion_node.op.units = UNASSIGNED
            conversion_node.units = to_units
            conversion_node.parent = scaled.parent
            scaled.parent = conversion_node
            offset_node.parent = conversion_node
            return conversion_node

        if cfactor == 1:
            node.units = node_units
            return node

        factor_node = ast.Constant(cfactor)
        factor_node.units = to_units / node_units

        operator_node = ast.Mult()
        operator_node.units = UNASSIGNED

        conversion_node = ast.BinOp(left=node, op=operator_node, right=factor_node)

        conversion_node.units = to_units

        conversion_node.parent = node.parent
        factor_node.parent = conversion_node
        node.parent = conversion_node
        operator_node.parent = conversion_node

        return conversion_node

    def generic_visit(self, node):
        return super().generic_visit(node)

    def visit(self, node):

        # assign parents to each node
        for child in ast.iter_child_nodes(node):
            child.parent = node

        old_units = node.units
        to_return = super().visit(node)
        if (
            not hasattr(to_return, "units")
            or to_return.units != old_units
            or self.convertlock
        ):
            if self.debug:
                self.something_changed(node)
            else:
                self.something_changed()

        return to_return

    def visit_Module(self, node: ast.Module):
        # important because we will need to access the module later when running
        # load statements
        self._module = node
        # Python's rule: a name assigned anywhere in a function is local throughout
        # it, so it never refers to a global of the same name (see is_static_global)
        self.assigned_names = {
            n.id
            for n in ast.walk(node)
            if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
        }
        return self.generic_visit(node)

    def visit_FunctionDef(self, node):
        if self.debug:
            stringappended = getattr(self, "_stringappended", False)
            if not stringappended:
                self._stringappended = True
                node.body.insert(
                    0,
                    ast.parse(f"print('INSIDE FUNCTION {self.func.__name__}')").body[0],
                )
                node.body[0] = ast.fix_missing_locations(
                    InitialLoadVisitor(self.func).visit(node.body[0])
                )
        return self.generic_visit(node)

    def is_static_global(self, node: ast.AST) -> bool:
        """Checks whether an expression depends only on global variables and constant
        keys, e.g. `K100`, `ureg.K` or `DYCK_PESCHKE_95_COEFFS["p0"]`. Such expressions
        have exactly one value, so are just overwritten once here. Non_static expressions
        return `False`.
        """
        # a global name, as long as no argument or local variable shadows it. (Local
        # variables are all assigned names, not only those whose units are known yet.)
        if isinstance(node, ast.Name):
            arguments = inspect.signature(self.func).parameters
            return (
                node.id in self.func.__globals__
                and node.id not in arguments
                and node.id not in self.assigned_names
            )
        # an attribute of something static, e.g. ureg.K
        if isinstance(node, ast.Attribute):
            return self.is_static_global(node.value)
        # something static indexed with a constant key, e.g. COEFFS["p0"]
        if isinstance(node, ast.Subscript):
            return isinstance(node.slice, ast.Constant) and self.is_static_global(
                node.value
            )
        # a quantity written inside the function, e.g. pQ(1, f"mol_{gas}/kg"), as
        # long as all its arguments are literals. (The gas argument counts as a
        # literal once it has been replaced, see handle_generic_gas_variable.)
        if isinstance(node, ast.Call):
            return (
                self.is_static_global(node.func)
                and eval(ast.unparse(node.func), self.func.__globals__) is pQ
                and all(self.is_literal(a) for a in node.args)
                and all(self.is_literal(k.value) for k in node.keywords)
            )
        return False

    def is_literal(self, node: ast.AST) -> bool:
        """Checks whether an expression consists only of literals, e.g. `1`, `-1e-6`,
        `"kg"` or `f"mol_He/kg"`.
        """
        if isinstance(node, ast.Constant):
            return True
        if isinstance(node, ast.UnaryOp):
            return self.is_literal(node.operand)
        # f-strings: the JoinedStr holds the pieces, FormattedValue the {...} parts
        if isinstance(node, ast.JoinedStr):
            return all(self.is_literal(v) for v in node.values)
        if isinstance(node, ast.FormattedValue):
            return self.is_literal(node.value)
        return False

    def inline_static_global(self, node: ast.AST) -> ast.Constant | None:
        """Evaluates a static global expression (see `is_static_global`) once.

        If the value is a quantity, returns an `ast.Constant` holding its magnitude,
        with the quantity's units attached to the new node (`visit_Constant` keeps
        these units, as it only gives units to constants that have none yet).

        If the value is a plain number (e.g. `FACTOR = 2.5`, or `np.pi`), the same
        is done, with dimensionless units, as in Pint.

        If the value is anything else (a module, a function, a class, a dict, a
        bool...), returns None, and the node is left as it is.
        """
        value = eval(ast.unparse(node), self.func.__globals__)
        # a quantity: an instance with magnitude and units. (The class PAGOSQuantity
        # itself also has these attributes, as properties, e.g. when it appears in a
        # type annotation like `T: float | PAGOSQuantity`; it is not a quantity.)
        is_quantity = hasattr(value, "magnitude") and hasattr(value, "units")
        if is_quantity and not isinstance(value, type):
            magnitude, units = value.magnitude, value.units
        elif isinstance(value, Real) and not isinstance(value, bool):
            magnitude, units = value, ureg.dimensionless
        else:
            return None

        # only plain numbers can be written into the source code as a literal
        if not isinstance(magnitude, Real):
            raise NotImplementedError(
                f"Cannot inline `{ast.unparse(node)}` into {self.func.__name__}: "
                f"only quantities with a single number as magnitude are supported, "
                f"not {type(magnitude).__name__}."
            )

        # int() and float() also turn numpy numbers into plain Python numbers, which
        # unparse cleanly. Integers stay integers, e.g. for range(N) or c[N].
        if isinstance(magnitude, Integral):
            literal = int(magnitude)
        else:
            literal = float(magnitude)
        new_node = ast.copy_location(ast.Constant(literal), node)
        new_node.units = units
        if hasattr(node, "parent"):
            new_node.parent = node.parent
        return new_node

    def visit_Name(self, node: ast.Name):
        if isinstance(node.ctx, ast.Load):
            # 1.a: global variables loaded into the function, e.g. K100 -> 100.0 [K]
            if self.is_static_global(node):
                inlined = self.inline_static_global(node)
                if inlined is not None:
                    return inlined

            # 1.b: the gas argument of a gas-dependent function, in the version
            # specialised for one gas: replaced by that gas as a constant
            # NOTE: if the user re-assigns gas by "gas = ..." inside their function
            # (which they should never do), this will cause an error!
            elif node.id == "gas" and self.gas is not None:
                node = self.handle_generic_gas_variable(node)

            # 1.c: a variable that only exists in local scope
            # (checked before 1.d, so that arguments re-assigned inside the
            # function, e.g. a = a.to("g"), get their new units)
            elif node.id in self.local_variables:
                # This finds Load nodes corresponding to previous Store nodes which
                # stored unit information
                if node.units is UNASSIGNED:
                    try:
                        node.units = self.local_variables[node.id]
                    except KeyError:
                        pass
                # This overwrites nodes that already have units but are assigned a
                # new value with Load.
                else:
                    # Will not work inside a re-assignment statement (e.g. x = x.to('kg')),
                    # because only from outside this statement should the new units be applied.
                    if node.id not in self.assigning:
                        node.units = self.local_variables[node.id]

            # 1.d: arguments to the function
            elif node.id in (self.input_units or {}):
                # generic argument units (e.g. mol_g) are made specific to the gas
                node.units = specialise_units(self.input_units[node.id], self.gas)

        return self.generic_visit(node)

    def handle_generic_gas_variable(self, node: ast.Name):
        # the gas argument is replaced by the gas this version is specialised for,
        # e.g. ABUNDANCES[gas] -> ABUNDANCES["Ar"], which is then static
        new_node = ast.copy_location(ast.Constant(self.gas), node)
        new_node.units = UNASSIGNED
        return new_node

    def visit_Subscript(self, node: ast.Subscript):
        # Handle case 2: Subscript -> <THING BEING SUBSCRIPTED>
        #                          -> <SLICE>
        #                          -> Load

        # A global indexed with a constant key, e.g. DYCK_PESCHKE_95_COEFFS["p0"],
        # has exactly one value, so we inline it now
        if isinstance(node.ctx, ast.Load) and self.is_static_global(node):
            inlined = self.inline_static_global(node)
            if inlined is not None:
                return inlined

        # Not static: the units come from the thing being subscripted
        if isinstance(node.ctx, ast.Load):
            value_units = node.value.units
            # the index, if it is a constant, e.g. 3 in c[3]. literal_eval also
            # handles negative indices (as a UnaryOperator must be evaluated)
            try:
                index = ast.literal_eval(node.slice)
            except ValueError:
                index = None
            # 2.a: one set of units for the whole thing, e.g. an array argument a
            #      with units u, a[i] -> u
            if not isinstance(value_units, list):
                node.units = value_units
            # 2.b: a list of units, e.g. c = get_G82_coeffs(): with a constant
            #    integer index, pick out the matching entry, c[3] -> <units of c>[3]
            elif isinstance(index, int):
                node.units = value_units[index]
            # any other index into a list of units cannot be resolved before the
            # function runs, so the units of the result would be unknown
            else:
                raise NotImplementedError(
                    f"Cannot determine the units of `{ast.unparse(node)}` in "
                    f"{self.func.__name__}: the elements of "
                    f"`{ast.unparse(node.value)}` have different units, so it can "
                    f"only be indexed with a constant integer."
                )
        return self.generic_visit(node)

    def visit_Attribute(self, node: ast.Attribute):
        # Handle case 3: Attribute -> Name -> Load
        #                          -> Load

        # An attribute of a global, e.g. some_module.SOME_CONSTANT, has exactly
        # one value, so we inline it now
        if isinstance(node.ctx, ast.Load) and self.is_static_global(node):
            inlined = self.inline_static_global(node)
            if inlined is not None:
                return inlined
        return self.generic_visit(node)

    def pair_targets_with_units(self, target: ast.AST, units):
        """Walks an assignment target and its units side by side, and yields
        (Name node, units) pairs for every variable being assigned to.

        The target may contain (nested) unpacking, e.g. `a, (b, c) = ...`, in
        which case `units` is expected to be a (nested) list of the same shape,
        e.g. `[u_a, [u_b, u_c]]`.

        Args:
            target (ast.AST): one target of an Assign node
            units: units of the value being assigned to `target`
        """
        # unpacking: pair each element of the target with the matching units
        if isinstance(target, (ast.Tuple, ast.List)):
            for i, elt in enumerate(target.elts):
                if isinstance(units, list):
                    elt_units = units[i]
                else:
                    # a single unit for the whole value, e.g. a, b = pQ([5, 2], 'cm'),
                    # or UNASSIGNED on early cycles: every element gets that unit
                    elt_units = units
                yield from self.pair_targets_with_units(elt, elt_units)
        # a plain variable: this is where the recursion stops
        elif isinstance(target, ast.Name):
            yield target, units
        # other targets (e.g. x[0] = ..., x.attr = ...) are not tracked

    def visit_Assign(self, node: ast.Assign):
        # Get every variable being assigned to, along with its units from the right
        # hand side. There can be multiple targets, e.g. with x = y = (1, 2), and
        # each target may unpack, e.g. with x, (y, z) = 1, (2, 3).
        pairs = [
            pair
            for t in node.targets
            for pair in self.pair_targets_with_units(t, node.value.units)
        ]

        # We keep track of whether or not we are down-tree of an Assigment node.
        # This is so that any reassignments (e.g. x = x.to('kg')) do not propagate
        # unit changes inside the reassignment itself
        for name_node, _ in pairs:
            self.assigning.append(name_node.id)

        # here we set the target units to those retrieved by node.value
        for name_node, u in pairs:
            if name_node.units != u:
                name_node.units = u
                self.local_variables[name_node.id] = u
                # lock changes for any NEW assignment, so that we have one more cycle for local variables to access
                # the newly changed units
                self.convertlock.add(name_node.id)

        # Finally, we need to put the units on the Assign node
        node.units = node.value.units

        to_return = self.generic_visit(node)

        # if a change happens downstream of the assignment, AFTER we have considered the Assign node itself,
        # we must lock changes for a potential new assignment that could happen later
        new_pairs = [
            pair
            for t in to_return.targets
            for pair in self.pair_targets_with_units(t, to_return.value.units)
        ]
        if any(name_node.units != u for name_node, u in new_pairs):
            for name_node, _ in pairs:
                self.convertlock.add(name_node.id)

        for _ in pairs:
            self.assigning.pop()
        return to_return

    def visit_Call(self, node: ast.Call):

        # A Monte Carlo call, mc(r)(x), becomes x * _mc_i: the factor _mc_i is passed
        # in as an argument (1 without MC). It is dimensionless, so x keeps its units.
        if is_mc_call(node, self.func.__globals__):
            name = self.mc_sites.own.get((node.lineno, node.col_offset))
            # inside a fixmc(r)(...), MC is blocked: mc(r)(x) is just x
            if name is None:
                return self.visit(node.args[0])
            factor = ast.Name(id=name, ctx=ast.Load())
            product = ast.BinOp(left=node.args[0], op=ast.Mult(), right=factor)
            for new_node in (factor, factor.ctx, product, product.op):
                new_node.units = UNASSIGNED
            return self.visit(
                ast.fix_missing_locations(ast.copy_location(product, node))
            )

        # A quantity written with literals, e.g. pQ(1e-6, f"mol_{gas}/kg"), has
        # exactly one value: inline it like a static global
        if self.is_static_global(node):
            inlined = self.inline_static_global(node)
            if inlined is not None:
                return inlined

        # A NumPy method called on a value with units, e.g. a.sum(axis=0), is
        # rewritten as the NumPy function, np.sum(a, axis=0), and then handled
        # like one (below). In fast mode, a may be a plain float, which has no
        # methods like .sum(); np.sum works on floats and arrays alike.
        if (
            isinstance(node.func, ast.Attribute)
            and node.func.attr in FUNCTION_OUTPUT_RULES
            and node.func.value.units not in (UNASSIGNED, None)
        ):
            node = self.method_to_numpy_function(node)

        # Handles case 4: 4) Call -> Name       -> Load
        #                         -> arg node 1
        #                         ...
        #                         -> arg node n

        # The function may be unit-aware itself (@unit_aware or @unit_lookup). We
        # find out by evaluating the called expression, and looking for the units
        # that the decorators store on the function. Evaluation is performed so
        # that not only functions but also their aliases, .fast attributes and
        # calls through a module (module.function) work. Only static expressions
        # are evaluated, so nothing is called here.
        called = None
        if self.is_static_global(node.func):
            called = eval(ast.unparse(node.func), self.func.__globals__)

        if is_unit_aware(called):
            # Call the fast version of the function, not the function itself.
            # The function itself is the normal-mode version: it returns
            # quantities. Inside this rewritten (fast) function, all values must
            # stay bare magnitudes, so a quantity must never come back from a
            # call. The fast version takes and returns bare magnitudes in the
            # declared units, which are exactly the units we assign to this node
            # and convert the arguments to below. (Only the normal-mode version
            # has `.fast`; after the first cycle we are already calling `.fast`.)
            if hasattr(called, "fast"):
                load = ast.Load()
                load.units = UNASSIGNED
                fast_attribute = ast.Attribute(value=node.func, attr="fast", ctx=load)
                fast_attribute.units = UNASSIGNED
                node.func = ast.copy_location(fast_attribute, node.func)

            # Pass our Monte Carlo factors on to the called function's sources, e.g.
            # g.fast(..., _mc_0=_mc_3) (see find_mc_sites). Calls inside fixmc(...)
            # have none, so the called function keeps its defaults of 1 there.
            present = {keyword.arg for keyword in node.keywords}
            passed = self.mc_sites.calls.get((node.lineno, node.col_offset), {})
            for callee_name, our_name in passed.items():
                if callee_name in present:  # added in an earlier cycle
                    continue
                value = ast.Name(id=our_name, ctx=ast.Load())
                keyword = ast.keyword(arg=callee_name, value=value)
                for new_node in (value, value.ctx, keyword):
                    new_node.units = UNASSIGNED
                node.keywords.append(ast.copy_location(keyword, node))

            # output units of the called function, made specific to the gas it is
            # called with if they are generic
            gas = self.find_gas_of_call(node, called)
            node.units = specialise_units(called.units_out, gas)

            # Convert the arguments to the units the called function expects.
            # Each argument is paired with its parameter by name, using the
            # called function's signature: positional arguments by their
            # position, keyword arguments by their keyword.
            parameter_names = list(inspect.signature(called).parameters)
            for i, arg in enumerate(node.args):
                if isinstance(arg, ast.Starred):
                    raise NotImplementedError(
                        f"Cannot convert `{ast.unparse(arg)}` in "
                        f"{self.func.__name__}: *args cannot be passed to the "
                        f"unit-aware function {called.__name__}."
                    )
                node.args[i] = self.convert_argument(
                    arg, parameter_names[i], called, gas
                )
            for keyword in node.keywords:
                if keyword.arg is None:
                    raise NotImplementedError(
                        f"Cannot convert `**{ast.unparse(keyword.value)}` in "
                        f"{self.func.__name__}: **kwargs cannot be passed to "
                        f"the unit-aware function {called.__name__}."
                    )
                keyword.value = self.convert_argument(
                    keyword.value, keyword.arg, called, gas
                )

        # otherwise it might be the .to() method, which also has assigned units
        elif (
            isinstance(node.func, ast.Attribute)
            and node.func.attr == "to"
            and node.func.value.units is not UNASSIGNED
        ):
            variable_to_convert_node = node.func.value
            # Lock changes for one cycle in case an existing variable has been overwritten
            if isinstance(variable_to_convert_node, ast.Name):
                self.convertlock.add(variable_to_convert_node.id)

            to_units = self.find_units_of_to(node)
            new_node = self.convert_node_units(variable_to_convert_node, to_units)

            node = new_node

        # any other method called on a value with units, e.g. a.sum(): the units
        # of the result are unknown, and would otherwise be silently dropped
        elif isinstance(node.func, ast.Attribute) and node.func.value.units not in (
            UNASSIGNED,
            None,
        ):
            raise NotImplementedError(
                f"Cannot determine the units of `{ast.unparse(node)}` in "
                f"{self.func.__name__}: the method `.{node.func.attr}()` is not "
                f"supported on values with units."
            )

        # otherwise it could be a NumPy function, e.g. np.exp(x) or np.sum(x)
        # (the .to() branch above may have replaced the call with a conversion)
        if isinstance(node, ast.Call):
            self.handle_numpy_function(node)

        return self.generic_visit(node)

    def convert_argument(
        self, arg: ast.AST, parameter: str, called, gas: str | None
    ) -> ast.AST:
        """Converts an argument of a call to a unit-aware function to the units that
        function expects for `parameter`.

        Args:
            arg (ast.AST): the argument in the call
            parameter (str): name of the parameter of `called` it is passed to
            called: the called unit-aware function
            gas (str | None): the gas it is called with
        """
        u = (called.default_units_in or {}).get(parameter)
        # parameters whose units the called function ignores (None or not declared),
        # e.g. the gas, are not converted
        if u is None:
            return arg
        # a value whose units PAGOS ignores (None) cannot be converted to the units
        # the called function expects, e.g. an argument declared as None here
        if arg.units is None:
            raise TypeError(
                f"Cannot call {called.__name__} from {self.func.__name__}: "
                f"its argument `{parameter}` expects units of {format_units(u)}, "
                f"but PAGOS ignores the units of `{ast.unparse(arg)}` (None), so it "
                f"cannot convert it. If it is an argument of "
                f"{self.func.__name__}, declare its units in the decorator."
            )
        return self.convert_node_units(arg, specialise_units(u, gas))

    def find_units_of_to(self, node: ast.Call) -> pint.Unit:
        """The units in a call of .to(), which must be known before the function runs:
        written there as a string or f-string, or a global constant."""
        given = [*node.args, *(k.value for k in node.keywords if k.arg == "other")]
        if given:
            arg = self.visit(given[0])  # replaces gas in an f-string by e.g. "Ne"
            if self.is_literal(arg) or self.is_static_global(arg):
                units = eval(ast.unparse(arg), self.func.__globals__)
                if isinstance(units, (str, pint.Unit)):
                    return ureg.Unit(units)
        raise NotImplementedError(
            f"Cannot determine the units in `{ast.unparse(node)}` in "
            f'{self.func.__name__}: write them as a string, e.g. .to("mol_Ar/kg") or '
            f'.to(f"mol_{{gas}}/kg"), or as a constant defined outside the function.'
        )

    def find_gas_of_call(self, node: ast.Call, called) -> str | None:
        """The gas a unit-aware function is called with, e.g. "Ar" for
        calc_Cstar("Ar", T, S). None if it is only known when the function runs (e.g. a
        loop variable): generic units then stay generic."""
        parameters = list(inspect.signature(called).parameters)
        if "gas" not in parameters:
            return self.gas
        given = dict(zip(parameters, node.args))
        given |= {keyword.arg: keyword.value for keyword in node.keywords}
        arg = given.get("gas")
        if isinstance(arg, ast.Name) and arg.id == "gas":
            return self.gas
        if isinstance(arg, ast.Constant):
            return arg.value
        if arg is not None and self.is_static_global(arg):
            return eval(ast.unparse(arg), self.func.__globals__)
        return None

    def method_to_numpy_function(self, node: ast.Call) -> ast.Call:
        """Rewrites a method call as the equivalent NumPy function call, e.g.
        `a.sum(axis=0)` -> `np.sum(a, axis=0)`.
        """
        # the name numpy is imported under in the function's module, e.g. "np"
        numpy_names = [k for k, v in self.func.__globals__.items() if v is np]
        if not numpy_names:
            raise NotImplementedError(
                f"Cannot rewrite `{ast.unparse(node)}` in {self.func.__name__} as a "
                f"NumPy function: numpy is not imported in {self.func.__module__}."
            )

        # every node needs units (see visit), and the children their parent
        load = ast.Load()
        load.units = UNASSIGNED
        numpy_node = ast.Name(id=numpy_names[0], ctx=load)
        numpy_node.units = UNASSIGNED
        function_node = ast.Attribute(value=numpy_node, attr=node.func.attr, ctx=load)
        function_node.units = UNASSIGNED
        numpy_node.parent = function_node
        # the object the method was called on becomes the first argument
        new_node = ast.Call(
            func=function_node,
            args=[node.func.value, *node.args],
            keywords=node.keywords,
        )
        new_node.units = UNASSIGNED
        new_node.parent = node.parent
        for child in ast.iter_child_nodes(new_node):
            child.parent = new_node
        return ast.copy_location(new_node, node)

    def handle_numpy_function(self, node: ast.Call):
        """If `node` calls a NumPy function, converts its arguments and sets its
        units, according to the rules in numpy_rules (which follow Pint).
        """
        # Find out which function is called. Anything that cannot be evaluated from
        # the module globals (e.g. a method of a local variable) is not NumPy.
        try:
            f = eval(ast.unparse(node.func), self.func.__globals__)
        except Exception:  # noqa: BLE001 (any failure means: not a NumPy function)
            return
        name = getattr(f, "__name__", None)

        rule = get_numpy_rule(f)
        if rule is None:
            # Pint handles this NumPy function, but we have no rule for it (e.g.
            # np.prod or np.interp). If an argument has units, the units of the
            # result are unknown, and would otherwise be silently dropped.
            is_numpy_function_handled_by_pint = (
                name in HANDLED_UFUNCS or name in HANDLED_FUNCTIONS
            ) and getattr(np, name, None) is f
            any_arg_has_units = any(
                a.units not in (UNASSIGNED, None, ureg.dimensionless) for a in node.args
            )
            if is_numpy_function_handled_by_pint and any_arg_has_units:
                raise NotImplementedError(
                    f"Cannot determine the units of `{ast.unparse(node)}` in "
                    f"{self.func.__name__}: np.{name} is not supported on "
                    f"values with units."
                )
            return
        input_rule, output_rule, all_args_have_units = rule

        # ufuncs: all arguments carry units. Other functions: only the first
        # (further arguments like axis are plain numbers)
        n_unit_args = len(node.args) if all_args_have_units else 1
        unit_args = node.args[:n_unit_args]
        # wait for a later cycle, until the units of all these arguments are known
        if not unit_args or any(a.units is UNASSIGNED for a in unit_args):
            return

        # Arguments whose units PAGOS ignores (None), as in visit_BinOp: if the function
        # combines them with others (e.g. np.maximum, np.multiply), these must be ignored
        # too, or dimensionless. Literal zeros and NaNs fit any units.
        ignored = [a for a in unit_args if a.units is None]
        if ignored and (
            input_rule == "all_consistent" or output_rule in OUTPUT_OPERATIONS
        ):
            for a in unit_args:
                if (
                    a.units is not None
                    and a.units != ureg.Unit("dimensionless")
                    and not is_0_or_nan_literal(a)
                ):
                    raise PAGOSUnitError(None, a.units, node=ignored[0], combining=True)
            # so the units of the result are only known when the function is called,
            # unless they are always the same (e.g. radian for np.arctan2)
            if output_rule == "match_input" or output_rule in OUTPUT_OPERATIONS:
                node.units = None
                return

        # convert the arguments, according to the input rule
        if input_rule == "all_consistent":
            # the units of the first argument, but a literal zero or NaN takes any
            # units (e.g. np.maximum(0, a)), so the first argument that is neither
            not_0_or_nan = [a for a in unit_args if not is_0_or_nan_literal(a)]
            to_units = (not_0_or_nan or unit_args)[0].units
        elif input_rule is not None:
            to_units = ureg.Unit(input_rule)
        else:
            to_units = None
        if to_units is not None:
            for i in range(n_unit_args):
                if node.args[i].units is not None:
                    node.args[i] = self.convert_node_units(node.args[i], to_units)

        # set the units of the result, according to the output rule
        node.units = get_numpy_output_units(
            output_rule, [a.units for a in node.args[:n_unit_args]]
        )

    def visit_Constant(self, node: ast.Constant):
        # Number literals are dimensionless, as in Pint. Only constants that have no
        # units yet: inlined globals, conversion factors and literal zeros (see
        # convert_node_units) already have the units they should keep.
        if isinstance(node.value, Number) and node.units is UNASSIGNED:
            node.units = ureg.Unit("dimensionless")
        return self.generic_visit(node)

    def visit_Tuple(self, node: ast.Tuple):
        eltunits = []
        for elt in node.elts:
            eltunits.append(elt.units)
        if len(eltunits) == 0:
            node.units = UNASSIGNED
        elif all(eu == eltunits[0] for eu in eltunits):
            node.units = eltunits[0]
        else:
            node.units = eltunits
        return self.generic_visit(node)

    def visit_List(self, node: ast.List):
        eltunits = []
        for elt in node.elts:
            eltunits.append(elt.units)
        if len(eltunits) == 0:
            node.units = UNASSIGNED
        elif all(eu == eltunits[0] for eu in eltunits):
            node.units = eltunits[0]
        else:
            node.units = eltunits
        return self.generic_visit(node)

    def visit_UnaryOp(self, node: ast.UnaryOp):
        # -a and +a have the same units as a. (`not a` and `~a` have no units.)
        if isinstance(node.op, (ast.USub, ast.UAdd)):
            node.units = node.operand.units
        return self.generic_visit(node)

    def visit_BinOp(self, node: ast.BinOp):
        # This will perform all necessary conversions at any binary operation nodes.
        # How to read comments:
        #   a, b      : operands
        #   u_...     : units of ...
        #   -> u_...  : return in units of ...

        ret_node = copy.copy(node)

        # operation conversions that require a and b to have units:
        ua: pint.Unit = node.left.units
        ub: pint.Unit = node.right.units

        # units that PAGOS ignores (None): they are only known when the function is called
        if (
            (ua is None or ub is None)
            and ua is not UNASSIGNED
            and ub is not UNASSIGNED
            and node.units is UNASSIGNED
            and isinstance(
                node.op,
                (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Pow),
            )
        ):
            # a variable re-assigned on this pass gets its new units on the next one
            if any(
                isinstance(operand, ast.Name) and operand.id in self.convertlock
                for operand in (node.left, node.right)
            ):
                return self.generic_visit(node)
            # None with None, or with a dimensionless number, is left to Python
            # (and Pint) when the function is called:    -> None
            # None with any other units is refused: that operand is already a plain
            # number by then, so its units would silently be lost.
            ignored, other = (node.left, ub) if ua is None else (node.right, ua)
            if other is not None and other != ureg.Unit("dimensionless"):
                raise PAGOSUnitError(None, other, node=ignored, combining=True)
            ret_node.units = None
            return self.generic_visit(ret_node)

        if ua is not UNASSIGNED and ub is not UNASSIGNED and node.units is UNASSIGNED:
            if isinstance(node.op, (ast.Add, ast.Sub)):
                if is_0_or_nan_literal(node.left):
                    # 0 +- b:    0 to u_b -> u_b    (0 or NaN takes any units)
                    conv_left_node = self.convert_node_units(node.left, ub)
                    ret_node = ast.BinOp(conv_left_node, node.op, node.right)
                    ret_node.units = ub
                else:
                    # Pint decides the units of the result, and refuses ambiguous
                    # sums of temperatures (degC + degC). a +- 0 is a in u_a.
                    ur = ua
                    if not is_0_or_nan_literal(node.right):
                        ur = units_of_temperature_sum(ua, ub, node.op)
                    if ur == ub and ur != ua:
                        # a +- b:    a to u_b -> u_b    (e.g. delta_degC + degC:
                        # a difference is converted to the delta of u_b, as in Pint)
                        to_units = (
                            difference_units(ub)
                            if is_temperature_difference(ua)
                            else ub
                        )
                        conv_left_node = self.convert_node_units(node.left, to_units)
                        ret_node = ast.BinOp(conv_left_node, node.op, node.right)
                    else:
                        # a +- b:    b to u_a -> u_r    (u_r is u_a, or for
                        # differences of temperatures its delta, e.g. degC - degC;
                        # a difference b is converted to the delta of u_a, e.g.
                        # degC + delta_degF)
                        to_units = (
                            difference_units(ua)
                            if is_temperature_difference(ub)
                            else ua
                        )
                        conv_right_node = self.convert_node_units(node.right, to_units)
                        ret_node = ast.BinOp(node.left, node.op, conv_right_node)
                    ret_node.units = ur

            elif isinstance(node.op, ast.Mult):
                # a * b:    -> u_a * u_b
                ret_node.units = ua * ub

            elif isinstance(node.op, (ast.Div, ast.FloorDiv)):
                # a / b:    -> u_a / u_b
                ret_node.units = ua / ub

            # Pow does not need both inputs to have units, only the left-hand input
            elif isinstance(node.op, ast.Pow):
                # a ^ b:    -> u_a ^ b

                # b MUST be dimensionless
                if ureg.Unit(ub).dimensionless:
                    if ureg.Unit(ua).dimensionless:
                        # convert to true dimensionless (e.g. from % or permille)
                        new_left_node = self.convert_node_units(
                            node.left, ureg.Unit("dimensionless")
                        )
                        ret_node.left = new_left_node
                        ret_node.units = ureg.Unit("dimensionless")
                    else:
                        # If a is not dimensionless, b must be constant (otherwise the resultant unit could change depending on b)
                        # This means we should be able to evaluate the RHS as an expression involving only constants
                        try:
                            expfactor = eval(ast.unparse(node.right))
                        except:
                            raise NameError(
                                "Non-constant exponent of non-dimensionless base detected in function"
                            )
                        ret_node.units = ua**expfactor
                else:
                    raise NameError("Non-dimensionless exponent detected in function")

        if isinstance(node.right, ast.Name) and node.right.id in self.convertlock:
            return self.generic_visit(node)
        if isinstance(node.left, ast.Name) and node.left.id in self.convertlock:
            return self.generic_visit(node)

        return self.generic_visit(ret_node)

    def visit_Compare(self, node: ast.Compare):

        ret_node = copy.copy(node)
        # a literal 0 or NaN on the left, e.g. 0 < a, takes the units of the right
        first_comparator_units = node.comparators[0].units
        if is_0_or_nan_literal(node.left) and first_comparator_units not in (
            UNASSIGNED,
            None,
        ):
            ret_node.left = self.convert_node_units(node.left, first_comparator_units)
        ua = ret_node.left.units
        for i in range(len(ret_node.ops)):
            op = ret_node.ops[i]
            com = ret_node.comparators[i]
            ub = com.units
            if (
                isinstance(op, (ast.Eq, ast.NotEq, ast.Lt, ast.LtE, ast.Gt, ast.GtE))
                and ua != ub
                and ua is not UNASSIGNED
                and ub is not UNASSIGNED
                and node.units is UNASSIGNED
            ):
                # a $ b:    b to u_a -> u_a
                # where $ ∈ {==, !=, <, <=, >, >=}
                new_comparator_node = self.convert_node_units(
                    ret_node.comparators[i], ua
                )
                ret_node.comparators[i] = new_comparator_node

        # This blocks conversion if variable has been re-assigned on this pass,
        # giving the variables one more cycle to be updated before conversion
        if isinstance(node.left, ast.Name) and node.left.id in self.convertlock:
            return self.generic_visit(node)
        if any(
            isinstance(com, ast.Name) and com.id in self.convertlock
            for com in node.comparators
        ):
            return self.generic_visit(node)

        return self.generic_visit(ret_node)

    def visit_Return(self, node: ast.Return):

        # this performs conversion according to units_out
        ret_node = copy.copy(node)
        ur = node.value.units
        # declared output units, made specific to the gas if they are generic
        uo = specialise_units(self.output_units, self.gas)
        # A value whose units PAGOS ignores (None, e.g. an argument with None in
        # default_units_in) is left as it is: its units, if it has any, are only known
        # when the function is called, so the normal version converts it then (see
        # convert_result).
        if ur != uo and ur is not UNASSIGNED and ur is not None and uo is not None:
            new_value_node = self.convert_node_units(node.value, uo)
            ret_node = ast.Return(new_value_node)
            ret_node.units = new_value_node.units

        # This blocks conversion if variable has been re-assigned on this pass,
        # giving the variables one more cycle to be updated before conversion
        if isinstance(node.value, ast.Name) and node.value.id in self.convertlock:
            return self.generic_visit(node)

        return self.generic_visit(ret_node)

    def _print_whole_tree(self, node: ast.AST):
        _considered_node = node
        while hasattr(_considered_node, "parent"):
            _considered_node = _considered_node.parent
        print(ast.unparse(_considered_node))
