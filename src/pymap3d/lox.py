"""isometric latitude, meridian distance"""

from __future__ import annotations

try:
    from numpy import broadcast_arrays
except ImportError:
    pass

from math import pi, tau

from .mathfun import minimum

from ._typing import FloatArray, FloatLike, NDArray

from . import rcurve, rsphere
from .ellipsoid import Ellipsoid
from .latitude import (
    authalic2geodetic,
    geodetic2authalic,
    geodetic2isometric,
    geodetic2rectifying,
    rectifying2geodetic,
)
from .mathfun import atan2, cos, degrees, radians, sign, sin, tan
from .utils import cart2sph, sph2cart

__all__ = [
    "loxodrome_inverse",
    "loxodrome_direct",
    "meridian_arc",
    "meridian_dist",
    "departure",
    "meanm",
]

COS_EPS = 1e-9


def meridian_dist(lat: FloatLike | FloatArray, ell: Ellipsoid | None = None, deg: bool = True):
    """
    Computes the ground distance on an ellipsoid from the equator to the input latitude.

    Parameters
    ----------
    lat : array-like float
        geodetic latitude (degrees)
    ell : Ellipsoid, optional
         reference ellipsoid (default WGS84)
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Results
    -------
    dist : array-like float
         distance (meters)
    """
    return meridian_arc(0.0, lat, ell, deg)


def meridian_arc(
    lat1: FloatLike | FloatArray,
    lat2: FloatLike | FloatArray,
    ell: Ellipsoid | None = None,
    deg: bool = True,
):
    """
    Computes the ground distance on an ellipsoid between two latitudes.

    Parameters
    ----------
    lat1, lat2 : array-like float
        geodetic latitudes
    ell : Ellipsoid, optional
         reference ellipsoid (default WGS84)
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Results
    -------
    dist : array-like float
         distance (meters)
    """

    if deg:
        lat1, lat2 = radians(lat1), radians(lat2)

    rlat1 = geodetic2rectifying(lat1, ell, deg=False)
    rlat2 = geodetic2rectifying(lat2, ell, deg=False)

    return rsphere.rectifying(ell) * abs(rlat2 - rlat1)


def loxodrome_inverse(
    lat1: FloatArray,
    lon1: FloatArray,
    lat2: FloatArray,
    lon2: FloatArray,
    ell: Ellipsoid | None = None,
    deg: bool = True,
) -> tuple:
    """
    computes the arc length and azimuth of the loxodrome
    between two points on the surface of the reference ellipsoid

    like Matlab distance('rh',...) and azimuth('rh',...)

    Parameters
    ----------

    lat1 : array-like float
        geodetic latitude of first point
    lon1 : array-like float
        geodetic longitude of first point
    lat2 : array-like float
        geodetic latitude of second point
    lon2 : array-like float
        geodetic longitude of second point
    ell : Ellipsoid, optional
         reference ellipsoid (default WGS84)
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Results
    -------

    lox_s : array-like float
        distance along loxodrome (meters)
    az12 : array-like float
        azimuth of loxodrome (degrees/radians)

    Based on Deakin, R.E., 2010, 'The Loxodrome on an Ellipsoid', Lecture Notes,
    School of Mathematical and Geospatial Sciences, RMIT University, January 2010

    [1] Bowring, B.R., 1985, 'The geometry of the loxodrome on the
    ellipsoid', The Canadian Surveyor, Vol. 39, No. 3, Autumn 1985,
    pp.223-230.
    [2] Snyder, J.P., 1987, Map Projections-A Working Manual. U.S.
    Geological Survey Professional Paper 1395. Washington, DC: U.S.
    Government Printing Office, pp.15-16 and pp. 44-45.
    [3] Thomas, P.D., 1952, Conformal Projections in Geodesy and
    Cartography, Special Publication No. 251, Coast and Geodetic
    Survey, U.S. Department of Commerce, Washington, DC: U.S.
    Government Printing Office, p. 66.
    """

    if deg:
        lat1, lon1, lat2, lon2 = radians(lat1), radians(lon1), radians(lat2), radians(lon2)

    try:
        lat1, lon1, lat2, lon2 = broadcast_arrays(lat1, lon1, lat2, lon2)
    except NameError:
        pass

    # compute changes in isometric latitude and longitude between points
    disolat = geodetic2isometric(lat2, ell, False) - geodetic2isometric(lat1, ell, False)
    dlon = lon2 - lon1
    # take the shorter way around in longitude, including across the 180 degree meridian
    dlon = atan2(sin(dlon), cos(dlon))

    # compute azimuth
    az12 = atan2(dlon, disolat)
    aux = abs(cos(az12))

    # compute distance along loxodromic curve
    dist = meridian_arc(lat2, lat1, deg=False, ell=ell) / aux

    # straight east or west
    i = aux < COS_EPS
    try:
        dist[i] = departure(lon2[i], lon1[i], lat1[i], ell, deg=False)
    except (AttributeError, TypeError):
        if i:
            dist = departure(lon2, lon1, lat1, ell, deg=False)

    if deg:
        az12 = degrees(az12) % 360.0

    try:
        return dist.squeeze()[()], az12.squeeze()[()]
    except AttributeError:
        return dist, az12


def loxodrome_direct(
    lat1: FloatArray,
    lon1: FloatArray,
    rng: FloatArray,
    a12: FloatArray,
    ell: Ellipsoid | None = None,
    deg: bool = True,
) -> tuple:
    """
    Given starting lat, lon with arclength and azimuth, compute final lat, lon

    like Matlab reckon('rh', ...)
    except that "rng" in meters instead of "arclen" degrees of arc

    Parameters
    ----------
    lat1 : array-like float
        inital geodetic latitude (degrees)
    lon1 : array-like float
        initial geodetic longitude (degrees)
    rng : array-like float
        ground distance (meters)
    a12 : array-like float
        azimuth (degrees) clockwide from north.
    ell : Ellipsoid, optional
          reference ellipsoid
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Results
    -------
    lat2 : array-like float
        final geodetic latitude (degrees)
    lon2 : array-like float
        final geodetic longitude (degrees)
    """

    if deg:
        lat1, lon1, a12 = radians(lat1), radians(lon1), radians(a12)

    a12 = a12 % tau

    try:
        lat1, rng, a12 = broadcast_arrays(lat1, rng, a12)
        if (abs(lat1) > pi / 2).any():
            raise ValueError("-90 <= latitude <= 90")
        if (rng < 0).any():
            raise ValueError("ground distance must be >= 0")
    except NameError:
        if abs(lat1) > pi / 2:
            raise ValueError("-90 <= latitude <= 90")
        if rng < 0:
            raise ValueError("ground distance must be >= 0")

    #   compute rectifying sphere latitude and radius
    reclat = geodetic2rectifying(lat1, ell, deg=False)

    # compute the new points
    cosaz = cos(a12)
    lat2 = reclat + (rng / rsphere.rectifying(ell)) * cosaz
    # compute rectifying latitude
    lat2 = rectifying2geodetic(lat2, ell, False)
    # transform to geodetic latitude

    newiso = geodetic2isometric(lat2, ell, False)
    iso = geodetic2isometric(lat1, ell, False)

    # stability near singularities
    i = abs(cos(a12)) < COS_EPS
    dlon = tan(a12) * (newiso - iso)

    try:
        dlon[i] = sign(pi - a12[i]) * rng[i] / rcurve.parallel(lat1[i], ell, False)
    except (AttributeError, TypeError):
        if i:  # straight east or west
            dlon = sign(pi - a12) * rng / rcurve.parallel(lat1, ell, False)

    lon2 = lon1 + dlon

    if deg:
        lat2, lon2 = degrees(lat2), degrees(lon2)

    try:
        return lat2.squeeze()[()], lon2.squeeze()[()]
    except AttributeError:
        return lat2, lon2


def departure(
    lon1: FloatLike | FloatArray,
    lon2: FloatLike | FloatArray,
    lat: FloatLike | FloatArray,
    ell: Ellipsoid | None = None,
    deg: bool = True,
):
    """
    Computes the distance along a specific parallel between two meridians.

    like Matlab departure()

    Parameters
    ----------
    lon1, lon2 : array-like float
        geodetic longitudes (degrees)
    lat : array-like float
        geodetic latitude (degrees)
    ell : Ellipsoid, optional
          reference ellipsoid
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Returns
    -------
    dist: float
        ground distance (meters)
    """
    if deg:
        lon1, lon2, lat = radians(lon1), radians(lon2), radians(lat)

    # Shortest angular difference along the parallel (≤ 180°)
    dlon = (lon2 - lon1) % (2 * pi)
    dlon = minimum(dlon, 2 * pi - dlon)

    adist = rcurve.parallel(lat, ell, False)  # radius of parallel at lat
    return adist * dlon


def meanm(lat: NDArray, lon: NDArray, ell: Ellipsoid | None = None, deg: bool = True) -> tuple:
    """
    Computes geographic mean for geographic points on an ellipsoid

    like Matlab meanm()

    Parameters
    ----------
    lat : array of float
        geodetic latitude (degrees)
    lon : array of float
        geodetic longitude (degrees)
    ell : Ellipsoid, optional
          reference ellipsoid
    deg : bool, optional
         degrees input/output  (False: radians in/out)

    Returns
    -------
    latbar, lonbar: float
        geographic mean latitude, longitude
    """

    if deg:
        lat, lon = radians(lat), radians(lon)

    lat = geodetic2authalic(lat, ell, deg=False)

    x, y, z = sph2cart(lon, lat, 1.0)
    lonbar, latbar, _ = cart2sph(x.sum(), y.sum(), z.sum())
    latbar = authalic2geodetic(latbar, ell, deg=False)

    if deg:
        latbar, lonbar = degrees(latbar), degrees(lonbar)
    return latbar, lonbar
