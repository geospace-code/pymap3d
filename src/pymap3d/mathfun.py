"""
import from Numpy, and if not available fallback to math stdlib
"""

from __future__ import annotations

try:
    from numpy import arccos as acos
    from numpy import arcsin as asin
    from numpy import arcsinh as asinh
    from numpy import arctan as atan
    from numpy import arctan2 as atan2
    from numpy import arctanh as atanh
    from numpy import (
        cbrt,
        copysign,
        cos,
        degrees,
        exp,
        fmod,
        hypot,
        inf,
        isclose,
        isnan,
        linspace,
        log,
        minimum,
        multiply,
        power,
        radians,
        sign,
        sin,
        sqrt,
        tan,
    )
except ImportError:
    from math import (  # type: ignore
        acos,
        asin,
        asinh,
        atan,
        atan2,
        atanh,
        copysign,
        cos,
        degrees,
        exp,
        fmod,
        hypot,
        inf,
        isclose,
        isnan,
        log,
        radians,
        sin,
        sqrt,
        tan,
    )

    from operator import mul as multiply  # type: ignore[assignment]

    def minimum(x, y):  # type: ignore
        return min(x, y)

    def linspace(start: float, stop: float, num: int) -> list[float]:  # type: ignore
        """
        create a list of "num" evenly spaced numbers using range and increment,
        including endpoint "stop"
        """
        step = (stop - start) / (num - 1)
        return [start + i * step for i in range(num)]

    def power(x, y):  # type: ignore
        return pow(x, y)

    def sign(x) -> float:  # type: ignore
        """signum"""
        if x < 0:
            y = -1.0
        elif x > 0:
            y = 1.0
        else:
            y = 0.0

        return y


__all__ = [
    "acos",
    "asin",
    "asinh",
    "atan",
    "atan2",
    "atanh",
    "cbrt",
    "copysign",
    "cos",
    "degrees",
    "exp",
    "fmod",
    "hypot",
    "inf",
    "isclose",
    "isnan",
    "log",
    "minimum",
    "multiply",
    "linspace",
    "power",
    "radians",
    "sign",
    "sin",
    "sqrt",
    "tan",
]


def cube_root(x):
    """cube root function, handles negative numbers"""
    try:
        return cbrt(x)
    except NameError:
        if x < 0:
            return -power(-x, 1.0 / 3.0)
        else:
            return power(x, 1.0 / 3.0)
