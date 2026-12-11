"""
PAGOS
=====

Python Analysis of Groundwater and Ocean Samples.

Provides
--------
    1. `PAGOSQuantity` object, with value and unit. Units can be gas-specific.
    2. Functions for calculating the properties of water and dissolved gases.
    3. `TracerModel` object, for fitting the parameters of pre-defined or user-defined tracer models to data.
"""

__version__ = "1.0.0"
__author__ = "Stanley Scott and Chiara-Marlen Hubner"

from .core import pQ
from .modelling import TracerModel
