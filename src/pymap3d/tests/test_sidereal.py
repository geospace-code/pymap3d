from datetime import datetime
from math import radians

import pymap3d.haversine as pmh
import pymap3d.sidereal as pmd
import pytest
from pytest import approx

lon = -148
t0 = datetime(2014, 4, 6, 8)
sra = 2.90658
ha = 45.482789587392013


def test_sidereal():
    # http://www.jgiesen.de/astro/astroJS/siderealClock/
    tsr = pmd.datetime2sidereal(t0, radians(lon))

    assert tsr == approx(sra, rel=1e-5)
    assert isinstance(tsr, float)


def test_sidereal_astropy():
    pytest.importorskip("astropy")
    tsr = pmd.datetime2sidereal_astropy(t0, radians(lon))
    assert tsr == approx(sra, rel=1e-5)
    assert isinstance(tsr, float)


def test_sidereal_vallado():
    tsr = pmd.datetime2sidereal_vallado(t0, radians(lon))
    assert tsr == approx(sra, rel=1e-5)
    assert isinstance(tsr, float)


def test_anglesep():
    pytest.importorskip("astropy")
    assert pmh.anglesep(35, 23, 84, 20) == approx(ha)


def test_anglesep_meeus():
    # %% compare with astropy
    assert pmh.anglesep_meeus(35, 23, 84, 20) == approx(ha)


def test_anglesep_small_offsets():
    # On the equator, separation is the absolute longitude difference.
    assert pmh.anglesep_meeus(0, 0, -1e-9, 0, deg=False) == approx(1e-9, rel=1e-12)
    assert pmh.anglesep(0, 0, 1e-7, 0, force_non_astropy=True) == approx(
        1e-7, rel=1e-12
    )


def test_haversine_small_angles():
    np = pytest.importorskip("numpy")
    angles = np.array([-1e-4, 0, 1e-4], dtype=np.float32)
    expected = [2.5e-9, 0, 2.5e-9]
    assert pmh.haversine(angles) == approx(expected, rel=1e-6)
    assert pmh.haversine(angles.tolist()) == approx(expected, rel=1e-6)
