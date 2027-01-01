from math import radians

import pymap3d.vincenty as vincenty

import pytest
from pytest import approx

ll0 = [10, 20]
lat2 = [10.02137267, 10.01917819]
lon2 = [20.0168471, 20.0193493]
az2 = [218.00292856, 225.00336316]

sr1 = [3e3, 1e3]
az1 = [38, 45]
lat3 = (10.02137267, 10.00639286)
lon3 = (20.0168471, 20.00644951)
az3 = (218.00292856, 225.0011203)


@pytest.mark.parametrize("deg", [True, False])
@pytest.mark.parametrize(
    "lat,lon,srange,az,lato,lono",
    [
        (0, 0, 0, 0, 0, 0),
        (0, 0, 1.001875e7, 90, 0, 90),
        (0, 0, 1.001875e7, 270, 0, 270),
        (0, 0, 1.001875e7, -90, 0, 270),
        (0, 0, 2.00375e7, 90, 0, 180),
        (0, 0, 2.00375e7, 270, 0, 180),
        (0, 0, 2.00375e7, -90, 0, 180),
    ],
)
def test_vreckon_unit(deg, lat, lon, srange, az, lato, lono):
    if not deg:
        lat, lon, az, lato, lono = map(radians, (lat, lon, az, lato, lono))

    lat1, lon1 = vincenty.vreckon(lat, lon, srange, az, deg=deg)

    assert lat1 == approx(lato)
    assert isinstance(lat1, float)

    assert lon1 == approx(lono, rel=0.001)
    assert isinstance(lon1, float)


def test_az_vector():
    np = pytest.importorskip("numpy")
    az = np.array(az1)
    a, b = vincenty.vreckon(*ll0, sr1[0], az)
    assert a == approx(lat2)
    assert b == approx(lon2)


def test_both_vector():
    np = pytest.importorskip("numpy")
    sr = np.array(sr1)
    az = np.array(az1)

    a, b = vincenty.vreckon(10, 20, sr, az)
    assert a == approx(lat3)
    assert b == approx(lon3)


def test_float32():
    """must end, although rounding keeps float32 from reaching the tolerance"""
    np = pytest.importorskip("numpy")

    rng = np.random.default_rng(0)
    args = [rng.uniform(a, b, 20000) for a, b in ((-80, 80), (-180, 180), (1, 1e7), (0, 360))]

    lat, _ = vincenty.vreckon(*(v.astype(np.float32) for v in args))

    np.testing.assert_allclose(lat, vincenty.vreckon(*args)[0], atol=1e-3)
