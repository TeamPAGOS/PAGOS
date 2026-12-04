"""
Core functions for the PAGOS package. The Quantity shorthand `pQ` is included here, as well as
some internal functions/decorators and the framework for regular and fast unit processing.
"""

from __future__ import annotations

import ast
import inspect
import re
from collections.abc import Callable
from enum import Enum, auto
from functools import reduce, wraps
from inspect import signature
from itertools import combinations, cycle
from numbers import Number
from operator import mul as opmul
from textwrap import dedent
from typing import TypeAlias

import numpy as np
import pint
from pint.facets.nonmultiplicative.definitions import (
    OffsetConverter as _PintOffsetConverter,
)

from pagos.exceptions import ConversionError, DifferentGasesError, NoUnitsToConvertError
from pagos.old_units import PAGOSDimPatterns, PAGOSDims, PAGOSTransformations, PAGOSUnits

#    ┏━┓╻ ╻┏━┓┏┓╻╺┳╸╻╺┳╸╻ ╻         ┏━┓┏━╸┏━╸╻┏━┓╺┳╸┏━┓╻ ╻   ┏━┓╻ ╻┏━┓╺┳╸┏━╸┏┳┓
#    ┃┓┃┃ ┃┣━┫┃┗┫ ┃ ┃ ┃ ┗┳┛   ╺╋╸   ┣┳┛┣╸ ┃╺┓┃┗━┓ ┃ ┣┳┛┗┳┛   ┗━┓┗┳┛┗━┓ ┃ ┣╸ ┃┃┃
#    ┗┻┛┗━┛╹ ╹╹ ╹ ╹ ╹ ╹  ╹          ╹┗╸┗━╸┗━┛╹┗━┛ ╹ ╹┗╸ ╹    ┗━┛ ╹ ┗━┛ ╹ ┗━╸╹ ╹

"""
General way this works:
When we are not in fast mode, creating a PAGOS quantity with pQ(...) will create a more-or-less regular Pint quantity.
However, every time a mathematical operator is called, the conversions (e.g. in the case of ADD operators) or combinations
(e.g. in the case of MULTIPLY operators) of the units are *cached*.

When we are in fast mode, the cached conversions/combinations are recalled.
"""


# Enum for different kinds of operation - required for conversion/arithmetic caching (see wrappers and classes below)
class OperationKind(Enum):
    """
    Enum for operation kinds.
    """

    ADD = auto()
    SUBTRACT = auto()
    MULTIPLY = auto()
    LDIVIDE = auto()
    RDIVIDE = auto()
    POWER = auto()
    COMPARATIVE = auto()
    EXPONENTIATE = auto()
    LOGARITHM = auto()


# maps names of numpy operations to operation kinds and whether or not the operation is binary
numpy_operations_map = {
    "add": (OperationKind.ADD, True),
    "subtract": (OperationKind.SUBTRACT, True),
    "multiply": (OperationKind.MULTIPLY, True),
    "divide": (OperationKind.LDIVIDE, True),
    "true_divide": (OperationKind.LDIVIDE, True),
    "power": (OperationKind.POWER, True),
    "greater": (OperationKind.COMPARATIVE, True),
    "greater_equal": (OperationKind.COMPARATIVE, True),
    "less": (OperationKind.COMPARATIVE, True),
    "less_equal": (OperationKind.COMPARATIVE, True),
    "not_equal": (OperationKind.COMPARATIVE, True),
    "equal": (OperationKind.COMPARATIVE, True),
    "exp": (OperationKind.EXPONENTIATE, False),
    "exp2": (OperationKind.EXPONENTIATE, False),
    "log": (OperationKind.LOGARITHM, False),
    "log2": (OperationKind.LOGARITHM, False),
    "log10": (OperationKind.LOGARITHM, False),
}


# some resources for warning messages when nonmultiplicative arithmetic is detected
def op_as_str(opname):
    op_str_dict = {
        "__add__": "+",
        "__sub__": "-",
        "__mul__": "*",
        "__truediv__": "/",
        "__pow__": "^",
    }
    try:
        return op_str_dict[opname]
    except KeyError:
        return opname


warn_nonmult: bool = True
_warn_nonmult_in_unit_aware: bool = False


def set_warn_nonmult(value):
    global warn_nonmult
    warn_nonmult = value


def fast_pagos_operation(operation_kind: OperationKind, binary: bool):
    def _ufunc_decorator(ufunc):
        @wraps(ufunc)
        def wrapper(
            *inputs: PAGOSQuantity | tuple[PAGOSQuantity],
            **kwargs,
        ):
            operand1: PAGOSQuantity | Number

            if binary:
                operand2: PAGOSQuantity | Number
                operand1, operand2 = inputs

                if isinstance(operand1, PAGOSQuantity):
                    value1 = operand1.value
                    units1 = operand1.units
                else:
                    value1 = operand1
                    units1 = None
                if isinstance(operand2, PAGOSQuantity):
                    value2 = operand2.value
                    units2 = operand2.units
                else:
                    value2 = operand2
                    units2 = None

                id = hash((units1, units2, operation_kind))
            else:
                operand1 = inputs[0]

                if isinstance(operand1, PAGOSQuantity):
                    value1 = operand1.value
                    units1 = operand1.units
                else:
                    value1 = operand1
                    units1 = None

                id = hash((units1, operation_kind))

            def perform_unimplemented_calculation():
                # convert the input PagosQuantity objects into regular Pint Quantity objects
                qs_in = tuple(ccreg.Quantity(inpq.value, inpq.units) for inpq in inputs)
                # allow Pint to perform calculation on Pint Quantity objects
                result = pint.facets.numpy.quantity.NumpyQuantity.__array_ufunc__(
                    qs_in[0], ufunc, "__call__", *qs_in, **kwargs
                )
                # return PAGOSQuantity result
                return PAGOSQuantity(result._magnitude, result._units)

            def do_fast_ufunc_decoration():
                ### UNARY OPERATIONS ###
                if operation_kind in {
                    OperationKind.LOGARITHM,
                    OperationKind.EXPONENTIATE,
                }:
                    # logarithms/exponentiation can only work on dimensionless quantitites
                    # (except dB, but this should never come up in hydrology!)
                    dimless_op1 = PAGOSQuantity._ext_to(
                        ..., value1, units1, "dimensionless", id=id, pcid=id
                    )
                    return PAGOSQuantity(ufunc(dimless_op1.value), dimless_op1.units)

                ### BINARY OPERATIONS ###
                if operation_kind in {OperationKind.ADD, OperationKind.SUBTRACT}:
                    converted_op2 = PAGOSQuantity._ext_to(
                        ..., value2, ..., ..., id=id, pcid=id
                    )

                    return PAGOSQuantity(
                        ufunc(value1, converted_op2.value), converted_op2.units
                    )

                elif operation_kind in {
                    OperationKind.MULTIPLY,
                    OperationKind.LDIVIDE,
                    OperationKind.RDIVIDE,
                }:
                    combined_units = CatchConvert.mult_combis[id]
                    return PAGOSQuantity(ufunc(value1, value2), combined_units)

                elif operation_kind == OperationKind.POWER:
                    # transform any non-multiplicative units into delta-units
                    transformed_units_1 = CatchConvert.exp_transforms[id]
                    # no conversion necessary as exponent must be dimensionless
                    return PAGOSQuantity(
                        ufunc(value1, value2), transformed_units_1**value2
                    )

                elif operation_kind == OperationKind.COMPARATIVE:
                    converted_op2 = PAGOSQuantity._ext_to(
                        ..., value2, units2, units1, id=id, pcid=id
                    )
                    return ufunc(value1, converted_op2.value)

                else:
                    return perform_unimplemented_calculation()

            def do_slow_ufunc_decoration():
                # if there are non-multiplicative units (e.g. degC), we automatically replace these
                # with their delta-equivalents (NOTE: here by subtracting zero, perhaps not the most
                # efficient thing to do), and warning the user
                warn_about_nm_units = False
                # create Pint Quantity objects out of the values and units
                q1 = ccreg.Quantity(value1, units1)
                unchanged_q1 = q1
                if unchanged_q1._get_non_multiplicative_units():
                    warn_about_nm_units = True
                    q1 = unchanged_q1 - ccreg.Quantity(0, q1._units)
                if binary:
                    q2 = ccreg.Quantity(value2, units2)
                    unchanged_q2 = q2
                    warn_about_nm_units = True
                    q2 = unchanged_q2 - ccreg.Quantity(0, q2._units)

                ### UNARY OPERATIONS ###
                if operation_kind in {
                    OperationKind.LOGARITHM,
                    OperationKind.EXPONENTIATE,
                }:
                    # logarithms/exponentiation can only work on dimensionless quantitites
                    # (except dB, but this should never come up in hydrology!)
                    dimless_op1 = PAGOSQuantity(q1.magnitude, q1._units).to(
                        "dimensionless", id=id, pcid=id
                    )
                    converted_q1 = ccreg.Quantity(dimless_op1.value, dimless_op1.units)
                    q_result = ufunc(converted_q1)
                    ret = PAGOSQuantity(q_result._magnitude, q_result._units)

                ### BINARY OPERATIONS ###
                elif operation_kind in {OperationKind.ADD, OperationKind.SUBTRACT}:
                    # perform conversion of operand2
                    # during PAGOSQuantity.to(), CatchConvert.to() is called and the operation is cached
                    # NOTE: create new PAGOSQuantity from q2, instead of using operand2, as the delta-unit
                    # replacement may have caused changes
                    converted_op2 = PAGOSQuantity(q2.magnitude, q2._units).to(
                        q1._units, id=id, pcid=id
                    )
                    converted_q2 = ccreg.Quantity(
                        converted_op2.value, converted_op2.units
                    )
                    # result requires no conversion as q1 and converted_q2 are of the same units
                    q_result = ufunc(q1, converted_q2)
                    ret = PAGOSQuantity(q_result._magnitude, q_result._units)

                elif operation_kind in {
                    OperationKind.MULTIPLY,
                    OperationKind.LDIVIDE,
                    OperationKind.RDIVIDE,
                }:
                    # perform Pint multiplication/division, which does unit combination automatically
                    q_result = ufunc(q1, q2)
                    # store the unit combination
                    CatchConvert.mult_combis[id] = q_result._units
                    ret = PAGOSQuantity(q_result._magnitude, q_result._units)

                elif operation_kind == OperationKind.POWER:
                    # need to store any transformations of non-multiplicative units to deltas
                    # e.g. degC^2 -> delta_degC^2
                    CatchConvert.exp_transforms[id] = q1._units
                    # no conversion necessary as exponent must be dimensionless
                    q_result = ufunc(q1, q2)
                    ret = PAGOSQuantity(q_result._magnitude, q_result._units)

                elif operation_kind == OperationKind.COMPARATIVE:
                    # perform conversion of operand
                    # during PAGOSQuantity.to(), CatchConvert.to() is called and the operation is cached
                    # (same done here as in ADDITIVE)
                    converted_op2 = PAGOSQuantity(q2.magnitude, q2._units).to(
                        q1._units, id=id, pcid=id
                    )
                    converted_q2 = ccreg.Quantity(
                        converted_op2.value, converted_op2.units
                    )
                    resultbool = ufunc(q1, converted_q2)
                    ret = resultbool

                # TODO: ONGOING REPLACEMENT WITH CACHE SYSTEM
                else:
                    ret = perform_unimplemented_calculation()

                # a bit confusing: warn_about_nm_units means "is there anything to warn about?" and warn_nonmult
                # means "does the user want to be warned at all?"!
                if warn_about_nm_units and warn_nonmult:
                    print(
                        f"\nWARNING: While running your function, arithmetic involving non-multiplicative units came up:\n\t{unchanged_q1:~P} {ufunc.__name__} {unchanged_q2:~P}.\nThis is technically ambiguous, and PAGOS will replace the offending units with their delta-counterparts:\n\t{q1:~P} {ufunc.__name__} {q2:~P} = {q_result:~P}.\nPlease check that this is the intended behaviour of your function!\nTo disable this warning, run: `set_warn_nonmult(False)` before your code.\n"
                    )

                return ret

            if _are_calculations_fast():
                return do_fast_ufunc_decoration()
            else:
                return do_slow_ufunc_decoration()

        return wrapper

    return _ufunc_decorator


# TODO rename CatchConvert - it does catch and handle conversions but also acts as the generic class to construct Pint Quantity objects,
# so its functionality is not totally captured by this name.
class CatchConvert(pint.UnitRegistry.Quantity):
    # pairs of
    #   HASH(a units, b units, operation kind) : (conversion function, result units)
    # or, for comparison operators:
    #   HASH(a units, b units, operation kind) : conversion function
    conversions = {}

    # pairs of
    #   HASH(a units, b units, operation kind) : result units
    mult_combis = {}

    # pairs of
    #   HASH(a units, b units, operation kind) : delta-a units
    # for when non-multiplicative units are exponentiated
    exp_transforms = {}

    # pairs of
    # HASH(a units, b units, *contexts) : conversion function
    conversions_on_to_call = {}

    # pairs of
    # HASH(a units, b units, gas) : pre-transforms for PAGOSUnits
    pre_transforms = {}

    # single register to hold the details of the last conversion that happened in
    # _convert_magnitude_not_inplace
    current_conversion_register = None

    # conversions that happen explicitly through _finally_convert_to()
    final_conversions = {}

    def _convert_magnitude_not_inplace(self, other, *contexts, **ctx_kwargs):
        # can potentially get automatically called when operations are performed, not necessarily only when the user calls .to()!
        convfac = self._REGISTRY._get_conversion_factor(self._units, other)

        # Here we deal with offset units (e.g. degC -> K).
        # This should really only happen with single units, as compound units
        # (like degC / s) should be converted automatically to delta counterparts.
        # If there are any problems here, further investigation will be necessary.
        if convfac == 1:
            try:
                converter = (udef := self._REGISTRY._units[str(self.units)]).converter
                if isinstance(converter, _PintOffsetConverter) and self.units != other:
                    # TODO test if this works with prefixes before Kelvin (e.g. K -> mK)
                    if self.units == udef.reference:

                        def conv_func(x):
                            return converter.from_reference(x, False)
                    elif other == udef.reference:

                        def conv_func(x):
                            return converter.to_reference(x, False)
                    else:
                        raise ConversionError(
                            f"Conversion attempted from {self.units} to {other}. This is not supported!"
                        )
                else:

                    def conv_func(x):
                        return x
            except KeyError:

                def conv_func(x):
                    return x
        else:

            def conv_func(x):
                return x * convfac

        # store the unit to be converted, the unit to convert to, and the conversion function in a temporary register
        CatchConvert.current_conversion_register = conv_func

        return super()._convert_magnitude_not_inplace(other, *contexts, **ctx_kwargs)

    def to(self, other, *contexts, **ctx_kwargs):
        return super().to(other, *contexts, **ctx_kwargs)


class PAGOSQuantity:
    """
    Regular Pint Quantity wrapper which stores conversions and unit combinations in a cache.
    """

    units_cache = {}

    def __new__(cls, value, units=None, gas=None):
        inst = object.__new__(cls)

        # cache system to make sure strings are not redundantly parsed into UnitsContainer objects
        id = hash((units, gas))
        if isinstance(units, str):
            if id in PAGOSQuantity.units_cache:
                inst.units = PAGOSQuantity.units_cache[id]
            else:
                inst.units = ureg._parse_units_as_container(units)
                PAGOSQuantity.units_cache[id] = inst.units
        elif isinstance(units, pint.util.UnitsContainer):
            inst.units = units
        else:
            raise NotImplementedError("Type of units passed in is not implemented")

        # if there are PAGOS units yet to be assigned to a gas, we do that here
        # e.g. if we called PAGOSQuantity(5, 'mol_gas', 'He'), we get out PAGOSQuantity(5, 'mol_He')
        if gas:
            for u in inst.units:
                if str(ureg.Unit(u).dimensionality) in PAGOSDims:
                    # replace "_g" or "_gas" with "_<actual gas string", e.g. "_He"
                    stripped_unit = u.replace("_gas", "_" + gas).replace(
                        "_g", "_" + gas
                    )
                    inst.units = inst.units * ureg._parse_units_as_container(
                        "(" + stripped_unit + "/" + u + f")^{inst.units[u]}"
                    )
            PAGOSQuantity.units_cache[id] = inst.units

        if not isinstance(value, (Number, PAGOSQuantity, np.ndarray)):
            raise TypeError("value must be a number, PAGOSQuantity or numpy ndarray")
        # if we call PAGOSQuantity(PAGOSQuantity(val, unit_1), unit_2), return
        # PAGOSQuantity(val, unit_1).to(unit_2)
        if isinstance(value, PAGOSQuantity):
            selfQ = value
            pint_representation = ccreg.Quantity(selfQ.value, selfQ.units)
            converted_pint_repr = pint_representation.to(inst.units)
            value = converted_pint_repr.magnitude
        inst.value = value

        return inst

    # arithmetic operators
    @fast_pagos_operation(OperationKind.ADD, True)
    def __add__(self, other):
        return self + other

    @fast_pagos_operation(OperationKind.ADD, True)
    def __radd__(self, other):
        return self + other

    @fast_pagos_operation(OperationKind.SUBTRACT, True)
    def __sub__(self, other):
        return self - other

    @fast_pagos_operation(OperationKind.SUBTRACT, True)
    def __rsub__(self, other):
        return other - self

    @fast_pagos_operation(OperationKind.MULTIPLY, True)
    def __mul__(self, other):
        return self * other

    @fast_pagos_operation(OperationKind.MULTIPLY, True)
    def __rmul__(self, other):
        return self * other

    @fast_pagos_operation(OperationKind.LDIVIDE, True)
    def __truediv__(self, other):
        return self / other

    @fast_pagos_operation(OperationKind.RDIVIDE, True)
    def __rtruediv__(self, other):
        # there is a separate OperationKind for right divide, because the unit order matters
        # for example, 3 m / 2 s with right divide should cache
        #       (s, m) : m/s
        # and not
        #       (m, s) : m/s
        # because the latter, in right divide, corresponds to 2 s / 3 m -> ...m/s, which is wrong!
        return other / self

    @fast_pagos_operation(OperationKind.POWER, True)
    def __pow__(self, other):
        return self**other

    @fast_pagos_operation(OperationKind.POWER, True)
    def __rpow__(self, other):
        return other**self  # noqa # IF AN EXCEPTION IS THROWN HERE, NEED TO LOOK INTO HOW TO IMPLEMENT RPOW!

    # comparison operators
    @fast_pagos_operation(OperationKind.COMPARATIVE, True)
    def __eq__(self, value):
        return self == value

    @fast_pagos_operation(OperationKind.COMPARATIVE, True)
    def __gt__(self, value):
        return self > value

    @fast_pagos_operation(OperationKind.COMPARATIVE, True)
    def __lt__(self, value):
        return self < value

    @fast_pagos_operation(OperationKind.COMPARATIVE, True)
    def __ge__(self, value):
        return self >= value

    @fast_pagos_operation(OperationKind.COMPARATIVE, True)
    def __le__(self, value):
        return self <= value

    # string and representation
    def __repr__(self):
        if isinstance(self.value, (int, np.ndarray)):
            return f"<PAGOSQuantity({self.value}, '{self.units})>"
        elif isinstance(self.value, float):
            return f"<PAGOSQuantity({self.value:.9}, '{self.units}')>"

    def __str__(self):
        if isinstance(self.value, (int, np.ndarray)):
            return f"{self.value} {self.units}"
        elif isinstance(self.value, float):
            return f"{self.value:.9} {self.units}"

    # unary operators
    def __abs__(self):
        return PAGOSQuantity(abs(self.value), self.units)

    def __neg__(self):
        return PAGOSQuantity(-self.value, self.units)

    # numpy operators
    def __array_ufunc__(
        self,
        ufunc,
        method,
        *inputs: PAGOSQuantity | tuple[PAGOSQuantity],
        **kwargs,
    ):
        try:
            _opkind, _binary = numpy_operations_map[ufunc.__name__]
        except KeyError:
            _opkind = None
            _binary = False
        return fast_pagos_operation(_opkind, _binary)(ufunc)(*inputs)

    def _ext_to(self, a_value, a_units, b_units, id=None, pcid=None, *contexts):
        """
        External variant of to() function, only to be used in fast mode and only internally!
        Does not have ctx_kwargs argument (unlike to()), and really only exists so that we can
        use to() on non-PAGOSQuantity arguments (like 5% + 3 = 3.05, which has one unit-imbued
        argument and one float. The float has no .units attribute so we can't call
        `<5% object>.to(3.units)`. Instead, we use `_ext_to(5, UnitsContainer({'%':1}), None)`.
        """
        if not id:
            id = hash((a_units, b_units, *contexts))
        if not pcid:
            preconvert_id = hash((a_units, b_units))
        else:
            preconvert_id = pcid
        try:
            # pre-conversion of PAGOS-specific units
            pre_transformation_chain = CatchConvert.pre_transforms[preconvert_id]
            # perform pre-transformations from PAGOSUnits
            for tr in pre_transformation_chain:
                a_value = tr(ccreg, a_value)
            conversion_func, return_units = CatchConvert.conversions_on_to_call[id]
            return PAGOSQuantity(conversion_func(a_value), return_units)
        except KeyError:
            raise KeyError(
                f"Conversion {(a_units, b_units, *contexts)} not found in cache"
            )

    # x.to(u) converts x to units u
    def to(self, other, id=None, pcid=None, *contexts, **ctx_kwargs):
        # other == None should mean: don't bother with the conversion. Useful for conditional conversions.
        if other is None:
            return self
        # cache system to make sure strings are not redundantly parsed into UnitsContainer objects
        if isinstance(other, str):
            if other in PAGOSQuantity.units_cache:
                other = PAGOSQuantity.units_cache[other]
            else:
                other = ureg._parse_units_as_container(str_other := other)
                PAGOSQuantity.units_cache[str_other] = other
        elif isinstance(other, pint.util.UnitsContainer):
            pass
        else:
            raise NotImplementedError("Type of units passed in is not implemented")

        # NOTE: the following manual-entry id and pcid statements are also basically only
        # here because of the additive fast PAGOS binary operations. Because these
        # operations have to sometimes expect non-PAGOS objects like floats as operands,
        # it means that the hashing of units etc. is not that simple. We bypass this by
        # forcing an id (the same as the id created in fast_pagos_operation()) as the cache key,
        # instead of generating it inside to(). This assumes, among other things, that
        # ctx_kwargs will NOT be relevant if to() is called from inside __add__. I think
        # this is an okay assumption, as calling __add__(a, b) is actually calling a + b,
        # which by construction doesn't accept kwargs at all. Nevertheless if anything
        # goes wrong here, then *check* that this is working as intended!

        # If we need to revert back to what we had before, delete `if not id:` and
        # `if not pcid:`, but keep the code that is inside them! Delete the whole else
        # statement, though.

        if not id:
            id = hash((self.units, other, *contexts))

        if not pcid:
            try:
                preconvert_id = hash((self.units, other, ctx_kwargs["gas"]))
            except KeyError:
                preconvert_id = hash((self.units, other))
        else:
            preconvert_id = pcid

        if _are_calculations_fast():
            try:
                # pre-conversion of PAGOS-specific units
                pre_transformation_chain = CatchConvert.pre_transforms[preconvert_id]
                # perform pre-transformations from PAGOSUnits
                selfvalue = self.value
                for tr in pre_transformation_chain:
                    selfvalue = tr(ccreg, selfvalue)
                conversion_func, return_units = CatchConvert.conversions_on_to_call[id]
                return PAGOSQuantity(conversion_func(selfvalue), return_units)
            except KeyError:
                raise KeyError(
                    f"Conversion {(self.units, other, *contexts)} not found in cache"
                )
        else:
            """
            pre-conversion of PAGOS-specific units; this happens if we have, for example,
            mole_gas / kg -> gram_gas / kg
            Even though regular Pint contexts would work for this, there are two issues:
            1) Context transformations work on their own, but not when in compound units
               like A / kg -> B / kg,
            2) Transformations through contexts are hard to intercept with CatchConvert.
            So we handle it here instead
            """
            PAGOS_transformation_chain = []
            bare_PAGOS_transformation_chain = []
            other_units_replacements = []
            if any([u in PAGOSDims for u in ccreg.get_dimensionality(self.units)]):
                # match PAGOS-specific units across own units and other units

                # expand out the PAGOS-specific units of other into its factors
                # e.g. if other == <UnitsContainer({'cubic_centimeter_STP_Ar': 2, 'mole_Ar': -1})>,
                #      _otherunits_factor_sequence becomes [<Unit('cubic_centimeter_STP_Ar')>, <Unit('cubic_centimeter_STP_Ar')>, <Unit('mole_STP_Ar')>]
                _otherunits = list(other.copy().items())
                _otherunits_factor_sequence = [
                    [
                        ureg._parse_units_as_container(pair[0])
                        for i in range(int(pair[1]))
                    ]
                    # this bit deals with negative powers
                    + [
                        ureg._parse_units_as_container(pair[0] + "^-1")
                        for i in range(-int(pair[1]))
                    ]
                    # this bit deals with non-integer powers
                    + (
                        [
                            ureg._parse_units_as_container(
                                pair[0] + f"^{pair[1] - int(pair[1])}"
                            )
                        ]
                        if pair[1] - int(pair[1]) != 0
                        else []
                    )
                    for pair in _otherunits
                    if str(ccreg.Unit(pair[0]).dimensionality) in PAGOSDims
                ]
                # flatten and turn into Unit objects (instead of UnitsContainer)
                _otherunits_factor_sequence = [
                    ccreg.Unit(x) for xs in _otherunits_factor_sequence for x in xs
                ]

                # store requisite transformations
                # quite complicated as has to search through combinations of units as well
                # as single ones on the right hand side
                for _u in [
                    __u
                    for __u in self.units.items()
                    if str(ccreg.get_dimensionality(__u[0])) in PAGOSDims
                ]:
                    # creates a Unit out of tuple of unit + dimensionality
                    # e.g. _u == (mole_Ar, 2) -> u = <Unit('mole_Ar ** 2')>
                    u = ccreg.Unit(_u[0] + f"^{_u[1]}")

                    # extract the gas string on the unit
                    gas_str = reduce(
                        lambda acc, pat: acc.replace(pat[0], ""),
                        PAGOSDimPatterns,
                        re.split(r"[\[\]]", str(u.dimensionality))[1],
                    )

                    # raise error if attempting to convert from one gas to another
                    if "gas" in ctx_kwargs:
                        if gas_str not in ["gas", "g"] and ctx_kwargs["gas"] != gas_str:
                            raise DifferentGasesError(
                                f"Tried to convert a quantity of one gas ({gas_str}) to another ({ctx_kwargs['gas']})."
                            )
                    else:
                        if (
                            gas_str not in ["gas", "g"]
                            and "_" + gas_str not in str(other)
                            and "_gas" not in str(other)
                        ):
                            raise DifferentGasesError(
                                f"Tried to convert a quantity of one gas ({gas_str}) to another ({str(other)})."
                            )

                    l = len(_otherunits_factor_sequence)
                    # len(_otherunits_factor_sequence)**2 possible combinations of factors

                    # this horrible generator is explained below
                    which_factors_to_compare_generator = (
                        [
                            x
                            for x, digit in enumerate(
                                list(
                                    "".join("1" if j in ones else "0" for j in range(l))
                                )
                            )
                            if digit == "1"
                        ]
                        for n in range(1, l + 1)
                        for ones in combinations(range(l), n)
                    )
                    for i in range(l**2):
                        # On each loop, the following array gets more complex, selecting more and more factors
                        # i.e. if _otherunits_factor_sequence is 4 entries long, the loop produces
                        # [0] -> [1] -> [2] -> [3] -> [0, 1] -> [0, 2] -> [0, 3] -> ... -> [1, 2, 3] -> [0, 1, 2, 3]
                        # corresponding to
                        # 1000   0100   0010   0001   1100      1010      1001             1110         1111
                        indices_of_factors_to_compare = next(
                            which_factors_to_compare_generator
                        )

                        to_compare = reduce(
                            opmul,
                            [
                                _otherunits_factor_sequence[x]
                                for x in indices_of_factors_to_compare
                            ],
                            ccreg.Unit(""),
                        )

                        # check for "_gas" or "_g" suffixes on to_compare's units
                        # if they exist, we try to infer that the gas is the same as that provided
                        # in self.
                        try:
                            to_compare_new = reduce(
                                opmul,
                                (
                                    ccreg.Unit(
                                        x.replace("_gas", "_" + gas_str).replace(
                                            "_g", "_" + gas_str
                                        )
                                        + f"^{to_compare._units[str(x)]}"
                                    )
                                    for x in to_compare._units
                                ),
                                ccreg.Unit(""),
                            )
                        except pint.errors.UndefinedUnitError:
                            # UndefinedUnitError will be thrown if we attempt a conversion like "g_gas" -> "mol_gas" - WHICH gas?!
                            # TODO currently this will even fail when doing something like "g_gas" -> "kg_gas", even though this is not
                            # gas-dependent - fix this!
                            raise ConversionError(
                                "Attempted a conversion between two generically-suffixed units (with '_gas', '_g')."
                            )

                        if to_compare_new.is_compatible_with(u, pc):
                            # remove factors from the otherunit sequence
                            # if the conversion is valid, eventually the whole sequence should be popped/
                            # if something remains, a ValueError is raised (see below)
                            _otherunits_factor_sequence = [
                                _otherunits_factor_sequence[idx]
                                for idx in range(l)
                                if idx not in indices_of_factors_to_compare
                            ]
                            other_units_replacements.append(
                                (to_compare, to_compare_new)
                            )
                            # if the dimensionalities are actually different, perform a transformation
                            if to_compare_new.dimensionality != u.dimensionality:
                                transformation, bare_transformation = (
                                    PAGOSTransformations[
                                        hash(
                                            (
                                                str(u.dimensionality),
                                                str(to_compare_new.dimensionality),
                                            )
                                        )
                                    ][2:]
                                )
                                # store the transformation of a PAGOSUnit onto the transformation chain
                                PAGOS_transformation_chain.append(transformation)
                                bare_PAGOS_transformation_chain.append(
                                    bare_transformation
                                )
                            break
                    else:
                        raise ConversionError(
                            "There is a mismatch between gas-specific units on either side of the conversion."
                        )
                if len(_otherunits_factor_sequence) != 0:
                    raise ConversionError(
                        "There is a mismatch between gas-specific units on either side of the conversion."
                    )

            # Save the BARE transformation chain into a cache.
            # This is so that the pure functional relations between PAGOS units are saved,
            # to be recalled when we are in fast calculations mode (don't want to be dealing
            # with multiplying by expensive unit objects on calculation)
            CatchConvert.pre_transforms[preconvert_id] = bare_PAGOS_transformation_chain

            # create Pint Quantity objects out of the value and unit
            selfQ = ccreg.Quantity(self.value, self.units)
            # perform pre-transformations from PAGOSUnits
            for tr in PAGOS_transformation_chain:
                selfQ = tr(ccreg, selfQ)
            # change generic "_g" or "_gas" suffixes to specific ones determined by self
            for pair in other_units_replacements:
                other = other / pair[0]._units * pair[1]._units
            # perform rest of conversion (regular Pint conversions of normal units and prefixes)
            resultQ = selfQ.to(other, *contexts, **ctx_kwargs)
            # if a conversion didn't happen (i.e. units were equal), store identity function
            if not (cf := CatchConvert.current_conversion_register):
                cf = lambda x: x
            # otherwise store the conversion and resultant output units
            CatchConvert.conversions_on_to_call[id] = (cf, resultQ._units)
            CatchConvert.current_conversion_register = None
            # return result
            return PAGOSQuantity(resultQ._magnitude, resultQ._units)


# set up UnitRegistry class that will create Quantity objects from PAGOSQuantity type
class PAGOSRegistry(pint.registry.GenericUnitRegistry[PAGOSQuantity, pint.Unit]):
    """
    Default `UnitRegistry` from which all quantities dealt with by PAGOS should be derived.
    """

    Quantity: TypeAlias = PAGOSQuantity
    Unit: TypeAlias = pint.Unit


# set up UnitRegistry class that will create Quantity objects from CatchConvert type
class CatchConvertRegistry(pint.registry.GenericUnitRegistry[CatchConvert, pint.Unit]):
    """
    `UnitRegistry` for CatchConvert objects. Only to be used internally.
    """

    Quantity: TypeAlias = CatchConvert
    Unit: TypeAlias = pint.Unit


ccreg = CatchConvertRegistry()

"""
THE UNIT REGISTRY

This is the object from which ALL units within PAGOS and with which PAGOS should
interact will come from. If the user defines another UnitRegistry in their program, and then
attempts to use PAGOS, it will fail and throw: "ValueError: Cannot operate with Quantity and
Quantity of different registries."
"""
# unit registry
ureg = PAGOSRegistry()


# initialise units
for key in PAGOSUnits:
    ureg.define(PAGOSUnits[key])
    ccreg.define(PAGOSUnits[key])
pc = pint.Context("pc")
# initialise transformations
for key in PAGOSTransformations:
    tup = PAGOSTransformations[key]
    pc.add_transformation(tup[0], tup[1], tup[2])
ccreg.add_context(pc)

# global variable controlling whether or not PAGOSQuantity or FastPAGOSQuantity instances will
# be created when PAGOSQuantityFactory(...) is called (see that class below)
_FAST_CALCULATIONS = False


def _set_fast(value: bool):
    global _FAST_CALCULATIONS
    _FAST_CALCULATIONS = value


def _are_calculations_fast():
    return _FAST_CALCULATIONS


# shorthand alias
def pQ(value, units, gas=None):
    """
    Generates a unit-aware, MC-capable quantity.
    Usage:
    ```
    >>> my_quantity = pQ(5, 'm/s')
    <Quantity(5, 'meter / second')>
    ```
    """
    return PAGOSQuantity(value, units, gas)


# Registry of all unit_aware functions in the program
# Dict of lists, with entries following this structure:
#   str : [ dict(input args : input units),
#           dict(function locals : local units),
#           output units string,
#           AST for function,
#           function's __globals__ dictionary]
REGISTERED_UNIT_AWARE_FUNCTIONS: dict[
    str,
    list[
        dict[str, pint.util.UnitsContainer]
        | pint.util.UnitsContainer
        | ast.AST
        | None
        | dict
    ],
] = {}


def unit_aware(default_units_in: dict | None, units_out: str | None):
    # To avoid the user having to write ".to()" in all calculations involving temperature, unit_aware will
    # FORCE any nonmultiplicative units to their entry at default_units_in. The user will be appropriately warned.
    if default_units_in is not None:
        nonmult_units = {
            k: default_units_in[k]
            if ccreg.Quantity(0, default_units_in[k])._get_non_multiplicative_units()
            else None
            for k in default_units_in
        }
    else:
        nonmult_units = {}

    def _unit_aware(func: Callable):
        function_parameters = list(signature(func).parameters.keys())
        if any(v for v in nonmult_units.values()) and _warn_nonmult_in_unit_aware:
            print(
                f"WARNING: the function {func.__name__} has nonmultiplicative units. These will ALWAYS be converted as follows:"
            )
            for k in nonmult_units:  # noqa: PLC0206
                if nonmult_units[k] is not None:
                    print(k, "->", nonmult_units[k])

        input_arguments_units = {
            k: None if u is None else ureg.parse_units_as_container(u)
            for k, u in default_units_in.items()
        }
        output_units = units_out

        # get AST of func (dedent used so that functions defined inside other
        # functions do not have invalid whitespace at the beginning)
        _ast = ast.parse(dedent(inspect.getsource(func)))

        # Find the instances of when the function makes an assignment
        # from an external scope. These have to be artificially run
        # here so that the units associated with them can be recorded.
        _extern_assign_visitor = ExternalAssignmentVisitor()
        _extern_assign_visitor.visit(_ast)

        # Now these external assignments are unit-laden, we send a visitor
        # around the AST again, setting these units on any loading nodes
        # that access them.
        # Surgery is performed on nodes where unit conversions would occur.
        # Repeat until there are no more conversions.
        _unit_conv_transformer = UnitConversionTransformer(
            func, _extern_assign_visitor.ext_assigns
        )
        while True:
            _unit_conv_transformer.did_anything_change = False
            _ast = ast.fix_missing_locations(_unit_conv_transformer.visit(_ast))
            if not _unit_conv_transformer.did_anything_change:
                break

        exec(ast.unparse(_ast), globals())

        # the above exec statement defines a function __unit_aware_function
        # this is what will actually be returned
        __unit_aware_function.default_units_in = default_units_in  # noqa: F821
        __unit_aware_function.units_out = units_out  # noqa: F821
        return __unit_aware_function  # noqa: F821

    return _unit_aware


'''
def unit_aware(default_units_in: dict | None, units_out: str | None):
    """
    Decorator which makes a function unit aware, by setting default units in and units out. The default units are applied to float inputs and the resulting calculation is converted to the units out.
    """
    i_am_unit_aware: None  # free variable which acts as a tag, so that we can tell from outside the function if it's unit aware already (by evaluating: 'i_am_unit_aware' in <function>.__code__.co_freevars)

    # Nonmuliplicative units will cause ambiguity in additive calculations, which can especially be a problem
    # when the units have to be inferred (e.g. 5°C + 5K -> 5Δ°C + 5K, 5Δ°C - 267.15Δ°C, or 278.15K + 5K? The
    # nonmultiplicative handling system in fast_pagos_operation can "decide", but not consistently).

    # To avoid the user having to write ".to()" in all calculations involving temperature, unit_aware will
    # FORCE any nonmultiplicative units to their entry at default_units_in. The user will be appropriately warned.
    if default_units_in is not None:
        nonmult_units = {
            k: default_units_in[k]
            if ccreg.Quantity(0, default_units_in[k])._get_non_multiplicative_units()
            else None
            for k in default_units_in
        }
    else:
        nonmult_units = {}

    def _unit_aware(func: Callable):

        function_parameters = list(signature(func).parameters.keys())
        if any(v for v in nonmult_units.values()) and _warn_nonmult_in_unit_aware:
            print(
                f"WARNING: the function {func.__name__} has nonmultiplicative units. These will ALWAYS be converted as follows:"
            )
            for k in nonmult_units:  # noqa: PLC0206
                if nonmult_units[k] is not None:
                    print(k, "->", nonmult_units[k])

        # Register function as unit aware
        REGISTERED_UNIT_AWARE_FUNCTIONS[func.__name__] = [
            {
                k: None if u is None else ccreg.parse_units_as_container(u)
                for k, u in default_units_in.items()
            },
            {},
            units_out,
            ...,
            func.__globals__,
        ]

        function_parameters = list(signature(func).parameters.keys())
        if any(v for v in nonmult_units.values()) and _warn_nonmult_in_unit_aware:
            print(
                f"WARNING: the function {func.__name__} has nonmultiplicative units. These will ALWAYS be converted as follows:"
            )
            for k in nonmult_units:  # noqa: PLC0206
                if nonmult_units[k] is not None:
                    print(k, "->", nonmult_units[k])

        # this section deals with nested unit_aware decorations
        if "i_am_unit_aware" in func.__code__.co_freevars:
            if default_units_in is None and units_out is None:
                # skip layer of wrapping if there would be no change anyway
                return func
            _func: Callable = func.__wrapped__
            if default_units_in is None:  # (but units_out is NOT None)
                # keep already defined unit_aware-associated default_units_in but return with overriden units_out
                @wraps(_func)
                def wrapper(*args, **kwargs) -> PAGOSQuantity:
                    return _func(*args, **kwargs).to(units_out)

                return wrapper

            # Otherwise, if the wrapped function was already unit aware, AND neither of the outer default_units in
            # nor units_out were None, we will just pass func.__wrapped__ to @wraps (i.e. the inner, non-unit-aware function), overwriting the inner default_units_in and units_out
        else:
            _func = func

        # add AST to registry (dedent used so that functions defined inside other functions do not have invalid whitespace at the beginning)
        REGISTERED_UNIT_AWARE_FUNCTIONS[func.__name__][3] = ast.parse(
            dedent(inspect.getsource(func))
        )

        @wraps(_func)
        def wrapper(*args, **kwargs) -> PAGOSQuantity:
            # creation of i_am_unit_aware closure variable to use as tag (see declaration of this variable at top of unit_aware definition)
            nonlocal i_am_unit_aware

            # Pass through if there are no default_units_in given (NOTE: not just each entry being None, but the whole variable being None)
            if default_units_in is None:
                return _func(*args, **kwargs).to(units_out)

            # Execute the function with pQ(...) arguments instead of floats.
            # - if the argument is a PAGOSQuantity with no nonmultiplicative units -> do nothing
            # - if the argument has nonmultiplicative units -> FORCE argument every time to default_units_in
            # - if the argument is not a PAGOSQuantity but is default_units_in is None -> do nothing
            # - if the argument is not a PAGOSQuantity and has default_units_in -> make it a PAGOSQuantity with those units
            pQ_args = (
                args[i].to(nonmult_units[function_parameters[i]])
                if isinstance(args[i], PAGOSQuantity)
                else (
                    args[i]
                    if default_units_in[function_parameters[i]] is None
                    else pQ(args[i], default_units_in[function_parameters[i]])
                )
                for i in range(len(args))
            )
            pQ_kwargs = {
                k: kwargs[k].to(nonmult_units[k])
                if isinstance(kwargs[k], PAGOSQuantity)
                else (
                    kwargs[k]
                    if default_units_in[k] is None
                    else pQ(kwargs[k], default_units_in[k])
                )
                for k in kwargs
            }
            result = _func(*pQ_args, **pQ_kwargs)
            if units_out is None:
                return result
            else:
                try:
                    return result.to(units_out)
                except AttributeError:
                    raise NoUnitsToConvertError(
                        f"The function {func.__name__} tried to return something that is not a PAGOSQuantity (likely a float), but a conversion was attempted (units_out='{units_out}')!"
                    )

        # set default_units_in and units_out attributes to be accessed from the outside (from TracerModel)
        wrapper.default_units_in = default_units_in
        wrapper.units_out = units_out
        return wrapper

    return _unit_aware'''


class ExternalAssignmentVisitor(ast.NodeVisitor):
    def __init__(self):
        self.ext_assigns = {}
        super().__init__()

    def visit_Module(self, node: ast.Module):
        self._module = node
        self.generic_visit(node)

    def visit_Assign(self, node: ast.Assign):
        try:
            # We want to run the Assign statement, so that we can access what units are associated with the assignments
            body_with_only_assign_statement = [node]
            assign_tree = ast.Module(
                body_with_only_assign_statement, self._module.type_ignores
            )

            # execute the Assign statement. This allows us to find any constants
            _original_globals = set(globals())
            _globals = globals().copy()
            # this executes the assign statement, and the assigned variables are placed in self._globals
            exec(ast.unparse(assign_tree), _globals)
            newly_assigned_globals_set = set(_globals) - _original_globals
            assigned_quantities = {
                name: _globals[name] for name in newly_assigned_globals_set
            }
            # store unit information of local variables
            for target in node.targets:
                if isinstance(target, (ast.Tuple, ast.List)):
                    for elt in target.elts:
                        if elt.id in assigned_quantities:
                            elt.units = assigned_quantities[elt.id].units
                            self.ext_assigns[elt.id] = elt.units
                elif isinstance(target, ast.Name) and target.id in assigned_quantities:
                    if not hasattr(assigned_quantities[target.id], units):
                        # None is assigned to variables that do not have units.
                        # This is NOT the same as having 'dimensionless' as a unit.
                        target.units = None
                    else:
                        target.units = assigned_quantities[target.id].units
                    self.ext_assigns[target.id] = target.units

        except NameError:
            # NameError thrown when we are in an Assign statement involving function arguments rather than local variables
            # These are unimportant as their unit information is stored in the function decorator anyway
            pass

        self.generic_visit(node)


def generate_conv_node(node_in: ast.AST, op: ast.AST, factor: ast.Constant):
    conversion_node = ast.BinOp(left=node_in, op=op, right=ast.Constant(factor))
    conversion_node.units = node_in.left.units
    return conversion_node


class UnitConversionTransformer(ast.NodeTransformer):
    def __init__(self, func, external_assigns: dict[str : pint.util.UnitsContainer]):
        self.did_anything_change = False
        self.ext_assigns = external_assigns
        super().__init__()

    def something_changed(self):
        self.did_anything_change = True

    def visit_FunctionDef(self, node: ast.FunctionDef):
        # Changes name of function to that which we will access later
        node.name = "__unit_aware_function"
        return self.generic_visit(node)

    def visit_Name(self, node: ast.Name):
        if node.id in self.ext_assigns:
            # This finds Load nodes corresponding to previous Store nodes which
            # stored unit information
            if not hasattr(node, "units"):
                node.units = self.ext_assigns[node.id]
                self.something_changed()
            # This overwrites nodes that already have units but are assigned a
            # new value with Load. I'm not even sure this will ever be possible,
            # but I will print a debug message if it does get entered.
            else:
                print("DEBUG WARNING: ENTERED BAD AREA OF AST SURGERY")
                old_units = node.units
                node.units = self.ext_assigns[node.id]
                if node.units != old_units:
                    self.something_changed()

        return self.generic_visit(node)

    def visit_BinOp(self, node: ast.BinOp):
        # This will perform all necessary conversions at any binary operation nodes.
        # How to read comments:
        #   a, b      : operands
        #   [...]     : units of ...
        #   -> [...]  : return in units of ...

        ret_node = node

        if isinstance(node.op, ast.Add) and not hasattr(node, "units"):
            # a + b:    b to [a] -> [a]
            try:
                ua = node.left.units
                ub = node.right.units
                cfactor = ccreg._get_conversion_factor(ub, ua)

                transplanted_node = generate_conv_node(
                    node.right, ast.Mult(), ast._ConstantValue(cfactor)
                )

                ret_node = ast.BinOp(node.left, node.op, transplanted_node)
                ret_node.units = ua
                self.something_changed()
            except AttributeError:
                # AttributeError if units are not found on both nodes
                pass

        if isinstance(node.op, ast.Mult):
            print(node.left, "*", node.right)
            if not hasattr(node, "units"):
                # a * b:    -> [a] * [b]
                try:
                    ua = node.left.units
                    ub = node.right.units

                    ret_node.units = ua * ub
                    self.something_changed()

                except AttributeError:
                    # AttributeError if units are not found on both nodes
                    pass

        if isinstance(node.op, ast.Pow):
            print(node.left, "^", node.right)
            if not hasattr(node, "units"):
                # a ^ b:    -> [a] ^ b
                try:
                    ua = node.left.units
                    b = node.right.value

                    node.units = ua**b
                    self.something_changed()

                except AttributeError:
                    # AttributeError if units are not found on both nodes
                    pass

        return self.generic_visit(ret_node)

    def visit_Assign(self, node: ast.Assign):
        # This is for internal variable assignment, where the variable is
        # entirely confined to local scope
        if hasattr(node.value, "units"):
            for t in node.targets:
                if not hasattr(t, "units"):
                    t.units = node.value.units
                    self.local_variables[t.id] = t.units
                    self.something_changed()

        return self.generic_visit(node)

    def visit_Call(self, node: ast.Call):
        # this removes the decorator
        if isinstance(node.func, ast.Name) and node.func.id == "unit_aware":
            return
        return self.generic_visit(node)


#    ┏┳┓┏━┓┏┓╻╺┳╸┏━╸   ┏━╸┏━┓┏━┓╻  ┏━┓   ┏━┓╻ ╻┏━┓╺┳╸┏━╸┏┳┓
#    ┃┃┃┃ ┃┃┗┫ ┃ ┣╸    ┃  ┣━┫┣┳┛┃  ┃ ┃   ┗━┓┗┳┛┗━┓ ┃ ┣╸ ┃┃┃
#    ╹ ╹┗━┛╹ ╹ ╹ ┗━╸   ┗━╸╹ ╹╹┗╸┗━╸┗━┛   ┗━┛ ╹ ┗━┛ ╹ ┗━╸╹ ╹
"""
TODO Better documentation of how the PAGOSCalculator.unitaware and mc_possible work.
"""

MC_ENABLED = False


def set_mc(value: bool):
    global MC_ENABLED
    MC_ENABLED = value


def is_mc_enabled():
    return MC_ENABLED


FIRST_MC_PASS = True
MC_LIST: list[float | Callable] = []
MC_CYCLE: cycle

rng = np.random.default_rng()

# On the first call of an objective procedure, each call of an MC-aware method
# will create a new entry in MC_LIST (the MC factor by which to multiply the
# function result). On all other passes, we will cycle through this list (or,
# rather, a cycle object created from the list) to retrieve the same factors.
# This is so that every call to the objective function does NOT cause different
# factors (otherwise you always randomise the output and never land on the
# minimum of the objective function!). Instead, different LISTS of factors are
# produced for every time the fit function is called.

# TODO write explanation of why this could fail with conditionals in the objective
# function - better yet, write something to overcome conditionals!


def is_first_mc_pass():
    return FIRST_MC_PASS


def begin_new_mc_cycle():
    """Should be called before the first call of objfunc"""
    global FIRST_MC_PASS, MC_LIST
    FIRST_MC_PASS = True
    MC_LIST = []


def end_mc_cycle():
    """Should be called once minimize() has finished its business"""
    # Fast calculations will have been activated from the first call of the objective function. Here we deactivate.
    # _set_fast(False)


def end_of_first_mc_cycle_pass():
    """Should be called at the end of one fitting step"""
    global FIRST_MC_PASS, MC_CYCLE
    FIRST_MC_PASS = False
    MC_CYCLE = cycle(MC_LIST)
    _set_fast(True)


def cycle_mc_std(std):
    if FIRST_MC_PASS:
        factor = rng.normal(1, std)
        MC_LIST.append(factor)
    else:
        factor = next(MC_CYCLE)
    return factor


def cycle_mc_dist(dist):
    if FIRST_MC_PASS:
        ret = errfuncs[dist]
        MC_LIST.append(ret)
    else:
        ret = next(MC_CYCLE)
    return ret


# error functions dictionary for non-gaussian distributions
# TODO: implement this - should be lambdas involving other distribution types, like
# gamma or Lorentz. Needs to take into account units!
errfuncs = {}


def mc_possible(dist_std: str | float, override: bool = False):
    """Decorator factory for Monte Carlo utility. The resultant decorator will enable its decorated function to be
    varied according to a normal distribution, corresponding to `dist_std`. If `dist_std` is a float, it
    will be the standard deviation of that normal distribution. In future, strings will be allowed to denote pre-defined
    distributions

    Args:
        dist_std (str | float): Standard deviation of normal distribution from which the MC draws should be taken
        override (bool, optional): Whether or not to block internal functions from being MC-aware (i.e. to force `dist_std` to be the only source of uncertainty). Defaults to False.
    """

    def _mc_possible(func):
        """
        Decorates `func` to become MC-aware. When the function is run, the normal distribution supplied by the
        `mc_possible` factory is used whenever `func` is called to vary its output.
        """

        @wraps(func)
        def wrapper(*args, **kwargs):

            # Block the inner function from performing any MC business if blockinner is True
            # This is useful if the user wants to overwrite any uncertainties built-in to PAGOS
            if override:
                was_mc_enabled = MC_ENABLED
                set_mc(False)
                ret = func(*args, **kwargs)
                set_mc(was_mc_enabled)
            else:
                ret = func(*args, **kwargs)

            if MC_ENABLED:
                if isinstance(dist_std, Number):
                    ret = ret * cycle_mc_std(dist_std)
                elif isinstance(dist_std, str):
                    raise NotImplementedError(
                        "Custom MC distributions have not yet been implemented!"
                    )
                    # TODO later: custom distributions:
                    ret = cycle_mc_dist(dist_std)(ret)
                else:
                    raise TypeError("Argument dist_std must be str or float")
            return ret

        return wrapper

    return _mc_possible


# function alias for ease of use
mc = mc_possible
