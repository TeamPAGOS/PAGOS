from pagos.core import unit_aware
from pagos.units import pQ
import numpy as np


@unit_aware({"x": "dimensionless", "y": "cm"}, units_out="dimensionless")
def my_numpy_function(x, y):
    z = np.log(x)
    return z
