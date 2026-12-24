"""Tests for Karney's geodesic algorithms."""

import math

import pymap3d as pm
import pymap3d.ellipsoid as ellipsoid
import pymap3d.karney as karney
from math import radians

import pytest
from pytest import approx


class TestGeodesicInverse:
    def test_coincident_points(self):
        dist, azi1, azi2 = karney.geodesic_inverse(0, 0, 0, 0)
        assert dist == approx(0, abs=1e-6)

    def test_equatorial(self):
        """Quarter circumference along equator."""
        dist, azi1, azi2 = karney.geodesic_inverse(0, 0, 0, 90)
        assert dist == approx(1.001875e7, rel=0.001)
        assert azi1 == approx(90, abs=0.01)

    def test_meridional(self):
        """Pole to equator along meridian."""
        dist, azi1, azi2 = karney.geodesic_inverse(90, 0, 0, 0)
        assert dist == approx(1.00019657e7, rel=0.001)
        assert azi1 == approx(180, abs=0.01)

    def test_pole_to_pole(self):
        """North pole to south pole."""
        dist, azi1, azi2 = karney.geodesic_inverse(90, 0, -90, 0)
        assert dist == approx(2.000393145e7, rel=0.001)

    def test_near_antipodal(self):
        """Near-antipodal case where Vincenty struggles."""
        dist, azi1, azi2 = karney.geodesic_inverse(0, 0, 0.5, 179.5)
        assert dist == approx(1.9936e7, rel=0.01)

    def test_short_distance(self):
        """Short distance (~3km)."""
        dist, azi1, azi2 = karney.geodesic_inverse(10, 20, 10.02137267, 20.0168471)
        assert dist == approx(3e3, rel=0.01)

    def test_radians(self):
        dist, azi1, azi2 = karney.geodesic_inverse(0, 0, 0, math.pi / 2, deg=False)
        assert dist == approx(1.001875e7, rel=0.001)

    def test_agreement_with_vincenty(self):
        """For non-pathological cases, should agree with Vincenty."""
        pytest.importorskip("pymap3d.vincenty")
        import pymap3d.vincenty as vincenty

        lat1, lon1 = 40.0, -74.0
        lat2, lon2 = 48.8, 2.35

        dist_k, azi1_k, _ = karney.geodesic_inverse(lat1, lon1, lat2, lon2)
        dist_v, azi1_v = vincenty.vdist(lat1, lon1, lat2, lon2)

        assert dist_k == approx(dist_v, rel=1e-5)
        assert azi1_k == approx(azi1_v, rel=1e-4)


class TestGeodesicDirect:
    def test_zero_distance(self):
        lat2, lon2, azi2 = karney.geodesic_direct(0, 0, 90, 0)
        assert lat2 == approx(0, abs=1e-10)
        assert lon2 == approx(0, abs=1e-10)

    def test_equatorial_east(self):
        """Travel east along equator."""
        lat2, lon2, azi2 = karney.geodesic_direct(0, 0, 90, 1.001875e7)
        assert lat2 == approx(0, abs=0.01)
        assert lon2 == approx(90, abs=0.1)

    def test_north_from_equator(self):
        """Travel north from equator."""
        lat2, lon2, azi2 = karney.geodesic_direct(0, 0, 0, 1.00019657e7)
        assert lat2 == approx(90, abs=0.1)

    def test_roundtrip(self):
        """Direct then inverse should recover distance and azimuth."""
        lat1, lon1, azi1 = 40.0, -74.0, 45.0
        d = 1e6

        lat2, lon2, azi2 = karney.geodesic_direct(lat1, lon1, azi1, d)
        dist_back, azi1_back, _ = karney.geodesic_inverse(lat1, lon1, lat2, lon2)

        assert dist_back == approx(d, rel=1e-6)
        assert azi1_back == approx(azi1, abs=0.01)


class TestGeodesicLine:
    def test_endpoints(self):
        """First and last points should match the given endpoints."""
        lats, lons = karney.geodesic_line(0, 0, 0, 90, npts=10)
        assert lats[0] == approx(0, abs=1e-6)
        assert lons[0] == approx(0, abs=1e-6)
        assert lats[-1] == approx(0, abs=0.1)
        assert lons[-1] == approx(90, abs=0.1)

    def test_npts(self):
        lats, lons = karney.geodesic_line(0, 0, 45, 45, npts=50)
        assert len(lats) == 50
        assert len(lons) == 50


def test_inverse_direct_pole():
    """reference values from GeographicLib"""
    s12 = 5017021.351334979
    assert karney.geodesic_inverse(90, 0, 45, 30)[0] == approx(s12, abs=1e-6)
    lat, lon, _ = karney.geodesic_direct(90, 0, 150, s12)
    assert (lat, lon) == approx((45, 30), abs=1e-10)


class TestGeodesicArea:
    @pytest.mark.parametrize(
        "lats, lons, area, perimeter",
        [
            ([0, 0, 1, 1], [0, 1, 1, 0], 12308778361.469452, 443770.91724830196),
            ([45, 45, 45.001], [0, 0.001, 0.0005], 4381.190059483051, 314.68112385691484),
            ([10, 10, 20], [175, -175, 180], 606169104779.4294, 3556142.92721284),
            ([60, 60, 60], [0, 120, -120], 15797025696584.125, 17180928.458437745),
        ],
        ids=["1 degree box", "100 m triangle", "antimeridian", "around pole"],
    )
    def test_area(self, lats, lons, area, perimeter):
        """reference values from GeographicLib"""
        assert karney.geodesic_area(lats, lons) == approx((area, perimeter), rel=1e-9)
        # clockwise is negative
        assert karney.geodesic_area(lats[::-1], lons[::-1]) == approx((-area, perimeter), rel=1e-9)

        rlats, rlons = [radians(x) for x in lats], [radians(x) for x in lons]
        assert karney.geodesic_area(rlats, rlons, deg=False) == approx((area, perimeter), rel=1e-9)

    def test_too_few_points(self):
        with pytest.raises(ValueError):
            area, perim = karney.geodesic_area([0, 1], [0, 1])

class TestGeodesicCache:
    def test_default_ellipsoid_cache_reuse(self):
        g1 = karney._get_geodesic(None)
        g2 = karney._get_geodesic(None)
        assert g1 is g2

    def test_value_equivalent_ellipsoid_cache_reuse(self):
        wgs84 = pm.Ellipsoid.from_name("wgs84")
        equivalent = pm.Ellipsoid(wgs84.semimajor_axis, wgs84.semiminor_axis)
        g1 = karney._get_geodesic(wgs84)
        g2 = karney._get_geodesic(equivalent)
        assert g1 is g2

    def test_clear_ellipsoid_caches_resets_geodesic_cache(self):
        g1 = karney._get_geodesic(None)
        ellipsoid.clear_ellipsoid_caches()
        g2 = karney._get_geodesic(None)
        assert g1 is not g2
