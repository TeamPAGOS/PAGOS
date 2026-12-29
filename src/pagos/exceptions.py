"""Exception classes in PAGOS."""

from __future__ import annotations

import ast


class PAGOSUnitError(Exception):
    """A value would have to be converted into units of another dimension. Raised in
    three places:
    * when an input to a unit-aware function or model has the wrong units: raised
      with the name of the input (see core.convert_and_get_magnitude)
    * when the result of a unit-aware function cannot be converted to its units_out
      when the function is called: raised with the function's name as `output_of`
      (see core.convert_result)
    * when the units inside a unit-aware function do not fit together, while the
      function is rewritten (see core.rewrite_function): raised with the node whose
      units are wrong, and `locate` then adds to the message where that node is in
      the user's function. `combining` means that the node's units are ignored (None),
      but it is e.g. multiplied by something in `to_units`.
    """

    def __init__(
        self,
        from_units,
        to_units,
        node: ast.AST | None = None,
        input_name: str | None = None,
        function_name: str | None = None,
        output_of: str | None = None,
        combining: bool = False,
    ):
        self.node = node
        self.combining = combining
        self.from_units = from_units
        self.to_units = to_units
        if input_name is not None:
            of_function = f" of {function_name}" if function_name else ""
            message = (
                f"the input {input_name}{of_function} {_has_units(from_units, PLAIN)} "
                f"be converted to '{to_units}'"
            )
        elif output_of is not None:
            message = (
                f"the result of {output_of} {_has_units(from_units, PLAIN)} "
                f"be converted to '{to_units}'"
            )
        else:
            message = f"cannot convert '{from_units}' to '{to_units}'"
        super().__init__(message)

    def locate(self, func, source: str):
        """Add to the message where the error is in `func`.

        Args:
            func: the user's function
            source: the source of `func`, as it was parsed (dedented)
        """
        operand = _source_of(self.node, source)
        operation = _source_of(self.node.parent, source)
        line = func.__code__.co_firstlineno + self.node.lineno - 1
        if self.combining:
            problem = (
                f"be combined with a value in '{self.to_units}' "
                "(give the argument units instead of None)"
            )
        else:
            problem = f"be converted to '{self.to_units}'"
        self.args = (
            f"{operand} {_has_units(self.from_units, IGNORED)} {problem} "
            f"--- offense found when attempting {operation}\n"
            f'  in {func.__name__}, "{func.__code__.co_filename}", line {line}',
        )


class UnknownGasError(NotImplementedError, KeyError):
    """A gas that is not in GASES was asked for."""

    def __init__(self, gas, known_gases):
        super().__init__(
            f"PAGOS does not know the gas {gas!r}, only {', '.join(known_gases)}. "
            "Use pagos.add_gas to add another gas."
        )

    # a KeyError would show the message in quotes
    __str__ = Exception.__str__


# What the message says when from_units is None. None never means "unit-less" in
# PAGOS, so the two cases are told apart:
# * when a function is called, a value without units is a plain number
PLAIN = "is a plain number, so it cannot"
# * while a function is rewritten, None means PAGOS ignores the value's units (e.g. an
#   argument whose default_units_in entry is None): they are only known when the
#   function is called, too late for a conversion written into the code
IGNORED = "has units that PAGOS ignores (None), so it cannot"


def _has_units(units, if_none: str) -> str:
    # e.g. "has units 'kg', which cannot", or `if_none` if units is None
    if units is None:
        return if_none
    return f"has units '{units}', which cannot"


def _source_of(node: ast.AST, source: str) -> str:
    # The node's text in the user's code, on one line. Nodes made by the rewrite
    # may have no text of their own: they are written from the tree instead.
    text = ast.get_source_segment(source, node) or ast.unparse(node)
    return " ".join(text.split())
