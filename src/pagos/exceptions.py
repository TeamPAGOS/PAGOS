"""Exception classes in PAGOS."""

from __future__ import annotations

import ast


class PAGOSUnitError(Exception):
    """A value would have to be converted into units of another dimension. Raised in
    two places:
    * when an input to a unit-aware function or model has the wrong units: raised
      with the name of the input (see core.convert_and_get_magnitude)
    * when the units inside a unit-aware function do not fit together, while the
      function is rewritten (see core.rewrite_function): raised with the node whose
      units are wrong, and `locate` then adds to the message where that node is in
      the user's function.
    """

    def __init__(
        self,
        from_units,
        to_units,
        node: ast.AST | None = None,
        input_name: str | None = None,
        function_name: str | None = None,
    ):
        self.node = node
        self.from_units = from_units
        self.to_units = to_units
        if input_name is not None:
            of_function = f" of {function_name}" if function_name else ""
            message = (
                f"the input {input_name}{of_function} has units '{from_units}', "
                f"which cannot be converted to '{to_units}'"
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
        self.args = (
            f"{operand} has units '{self.from_units}', which cannot "
            f"be converted to '{self.to_units}' "
            f"--- offense found when attempting {operation}\n"
            f'  in {func.__name__}, "{func.__code__.co_filename}", line {line}',
        )


def _source_of(node: ast.AST, source: str) -> str:
    # The node's text in the user's code, on one line. Nodes made by the rewrite
    # may have no text of their own: they are written from the tree instead.
    text = ast.get_source_segment(source, node) or ast.unparse(node)
    return " ".join(text.split())
