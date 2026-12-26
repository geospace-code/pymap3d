"""
Compute angular separation in the sky using haversine

Note:
decimal points on constants made 0 difference in `%timeit` execution time

The Meeus algorithm is about 9.5% faster than Astropy/Vicenty on my PC,
and gives virtually identical result
within double precision arithmetic limitations
"""

import sys

from ._typing import FloatLike

try:
    from astropy.coordinates import angular_separation
except ImportError:
    pass

from .mathfun import asin, cos, degrees, multiply, radians, sin, sqrt

__all__ = ["anglesep", "anglesep_meeus", "haversine"]


def anglesep_meeus(
    lon0: FloatLike, lat0: FloatLike, lon1: FloatLike, lat1: FloatLike, deg: bool = True
) -> float:
    """
    Parameters
    ----------

    lon0 : float
        longitude of first point
    lat0 : float
        latitude of first point
    lon1 : float
        longitude of second point
    lat1 : float
        latitude of second point
    deg : bool, optional
          degrees input/output  (False: radians in/out)

    Returns
    -------

    sep_rad : float
        angular separation


    Meeus p. 109

    from "Astronomical Algorithms" by Jean Meeus Ch. 16 p. 111 (16.5)
    gives angular distance in degrees between two rightAscension,Declination
    points in the sky.  Neglecting atmospheric effects, of course.

    Meeus haversine method is stable all the way to exactly 0 deg.

    either the arrays must be the same size, or one of them must be a scalar
    """

    if deg:
        lon0 = radians(lon0)
        lat0 = radians(lat0)
        lon1 = radians(lon1)
        lat1 = radians(lat1)

    sep_rad = 2 * asin(
        sqrt(haversine(lat0 - lat1) + cos(lat0) * cos(lat1) * haversine(lon0 - lon1))
    )

    return degrees(sep_rad) if deg else sep_rad


def anglesep(
    lon0: FloatLike,
    lat0: FloatLike,
    lon1: FloatLike,
    lat1: FloatLike,
    deg: bool = True,
    force_non_astropy: bool = False,
):
    """
    Parameters
    ----------

    lon0 : float
        longitude of first point
    lat0 : float
        latitude of first point
    lon1 : float
        longitude of second point
    lat1 : float
        latitude of second point
    deg : bool, optional
          degrees input/output  (False: radians in/out)
    force_non_astropy : bool, optional
        if True, force use of Meeus method even if Astropy is available

    Returns
    -------

    sep_rad : float
        angular separation

    For reference, this is from astropy astropy/coordinates/angle_utilities.py
    Angular separation between two points on a sphere.
    """

    if deg:
        lon0 = radians(lon0)
        lat0 = radians(lat0)
        lon1 = radians(lon1)
        lat1 = radians(lat1)

    if "astropy" in sys.modules and not force_non_astropy:
        sep_rad = angular_separation(lon0, lat0, lon1, lat1)
    else:
        sep_rad = anglesep_meeus(lon0, lat0, lon1, lat1, deg=False)

    return degrees(sep_rad) if deg else sep_rad


def haversine(theta: FloatLike):
    """
    Compute haversine (half versine) of an angle

    Parameters
    ----------

    theta : array-like float
        angle (radians)

    Results
    -------

    htheta : array-like float
        haversine of `theta`

    https://en.wikipedia.org/wiki/Haversine
    Meeus p. 111
    """
    # Avoid cancellation when cos(theta) rounds to one.
    return sin(multiply(theta, 0.5)) ** 2
