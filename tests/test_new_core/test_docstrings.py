"""Tests for the "## Units" sections in the docstrings of decorated functions.

1) The decorators (@unit_aware / @unit_lookup) add a units section to docstrings
   that have none, and keep hand-written ones.

2) Hand-written units sections in the docstrings of the built-in functions match
   the units declared in their decorators. The sections are written by hand because
   IDEs show the docstring from the source code, so they could otherwise silently
   go out of date when a decorator changes. The format of the section is checked
   exactly (same as add_units_to_docstring writes it), but the units are compared
   by meaning, so they may be written in any order or spelling that pint
   understands, e.g. kg/m³/K, kg/K/m³ or kg/m^3/K.
"""

import inspect

import pytest

from pagos import new_gas, new_water
from pagos.new_core import get_unit_aware_function_info, unit_aware
from pagos.new_units import ureg

# 1) units sections added by the decorators


def test_units_are_added_to_docstring():
    @unit_aware({"a": "m", "b": "s^-1"}, "km/hr")
    def documented_speed(a, b):
        """Calculates a speed.

        Args:
            a: distance
            b: frequency
        """
        return a * b

    doc = documented_speed.__doc__
    assert "**default units in** — `a`:m, `b`:1/s" in doc
    assert "**default units out** — km/h" in doc
    # the units section comes before Args:
    assert doc.index("## Units") < doc.index("Args:")


def test_hand_written_units_in_docstring_are_kept():
    @unit_aware({"a": "m"}, "m")
    def documented_length(a):
        """Returns a length.

        ## Units
            hand-written
        """
        return a

    # no second units section is added
    assert documented_length.__doc__.count("## Units") == 1
    assert "hand-written" in documented_length.__doc__


# 2) hand-written units sections of the built-in functions

MODULES = [new_water, new_gas]

IN_LABEL = "    **default units in** — "
OUT_LABEL = "    **default units out** — "


def decorated_functions_with_units_section():
    """All functions defined in MODULES that are decorated (they have `.fast`) and
    whose source docstring has a hand-written units section."""
    functions = []
    for module in MODULES:
        for f in vars(module).values():
            is_decorated_here = hasattr(f, "fast") and f.__module__ == module.__name__
            # __wrapped__ is the original function, with the docstring as written
            if is_decorated_here and "## Units" in (f.__wrapped__.__doc__ or ""):
                functions.append(f)
    return functions


def parse_units_section(doc: str) -> tuple[dict, str]:
    """Reads the hand-written units section of a docstring, which must have the
    format that add_units_to_docstring writes:

        ## Units
            **default units in** — `T`:°C, `S`:‰
            **default units out** — kg/m³

    Returns:
        ({argument name: units as text}, units out as text)
    """
    lines = inspect.cleandoc(doc).splitlines()
    assert "## Units" in lines, 'the heading must be exactly "## Units"'
    start = lines.index("## Units")

    units_in, units_out = {}, None
    for line in lines[start + 1 :]:
        # the section ends at the first blank line
        if not line.strip():
            break
        if line.startswith(IN_LABEL):
            for pair in line.removeprefix(IN_LABEL).split(", "):
                name, text = pair.split(":", 1)
                units_in[name.strip("`")] = text
        elif line.startswith(OUT_LABEL):
            units_out = line.removeprefix(OUT_LABEL)
        else:
            raise AssertionError(f"unexpected line in the units section: {line!r}")
    assert units_out is not None, 'missing "**default units out**" line'
    return units_in, units_out


def to_units(text: str):
    """Turns units written in a docstring back into pint units. Handles the special
    texts that add_units_to_docstring writes: "no units", and lists "[u1, u2]"."""
    if text == "no units":
        return None
    if text.startswith("["):
        return [to_units(t) for t in text[1:-1].split(", ")]
    return ureg.Unit(text)


@pytest.mark.parametrize(
    "f", decorated_functions_with_units_section(), ids=lambda f: f.__name__
)
def test_hand_written_units_match_decorator(f):
    declared_in, declared_out = get_unit_aware_function_info(f.__name__)
    units_in, units_out = parse_units_section(f.__wrapped__.__doc__)

    # every argument with units is documented, with the same units (arguments
    # without units, e.g. the gas, are left out, as in add_units_to_docstring)
    expected_in = {k: u for k, u in (declared_in or {}).items() if u is not None}
    assert {name: to_units(text) for name, text in units_in.items()} == expected_in
    assert to_units(units_out) == declared_out
