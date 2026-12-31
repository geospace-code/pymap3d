import pymap3d.vincenty as vincenty

import pytest
from pytest import approx

from math import radians


@pytest.mark.parametrize("deg", [True, False])
def test_track2_unit(deg):
    np = pytest.importorskip("numpy")

    lat1, lon1 = 0.0, 80.0
    lat2, lon2 = 0.0, 81.0
    lat0 = [0.0, 0.0, 0.0, 0.0]
    lon0 = [80.0, 80.33333, 80.66666, 81.0]
    if not deg:
        lat1 = radians(lat1)
        lon1 = radians(lon1)
        lat2 = radians(lat2)
        lon2 = radians(lon2)
        lon0 = list(map(radians, lon0))

    lats, lons = vincenty.track2(lat1, lon1, lat2, lon2, npts=4, deg=deg)

    assert lats == approx(lat0)
    assert lons == approx(lon0)


def test_radian_inputs_not_modified():
    np = pytest.importorskip("numpy")

    # poles are the values adjusted internally
    lat = np.array([np.pi / 2, -np.pi / 2, 0.1])
    other = np.array([0.2, 0.3, 0.4])
    lat0 = lat.copy()
    lat.flags.writeable = False

    ref = vincenty.vdist(np.degrees(lat), 0.0, np.degrees(other), 0.0)
    dist, az = vincenty.vdist(lat, 0.0, other, 0.0, deg=False)
    assert dist == approx(ref[0])
    assert np.degrees(az) == approx(ref[1])

    vincenty.vdist(other, 0.0, lat, 0.0, deg=False)
    vincenty.vreckon(lat, 0.0, 1e3, 0.5, deg=False)

    assert (lat == lat0).all()
