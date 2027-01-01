"""Each check needs a fresh interpreter, since other tests import Astropy."""

import subprocess
import sys

import pytest

SETUP = """
import sys
from datetime import datetime
import pymap3d as pm
import pymap3d.haversine

t = datetime(2020, 1, 1)
"""


def run(code):
    subprocess.run([sys.executable, "-c", code], check=True)


def test_import_does_not_load_astropy():
    run(SETUP + "assert 'astropy' not in sys.modules")


def test_force_non_astropy_does_not_load_astropy():
    run(
        SETUP
        + """
pm.eci2ecef(7e6, 0.0, 0.0, t, force_non_astropy=True)
pm.ecef2eci(7e6, 0.0, 0.0, t, force_non_astropy=True)
pm.datetime2sidereal(t, 0.0, force_non_astropy=True)
pm.haversine.anglesep(35, 23, 84, 20, force_non_astropy=True)
assert 'astropy' not in sys.modules
"""
    )


def test_astropy_used_when_installed():
    pytest.importorskip("astropy")
    run(
        SETUP
        + """
from pymap3d.eci import eci2ecef_astropy, eci2ecef_numpy

xyz = pm.eci2ecef(7e6, 0.0, 0.0, t)
assert xyz == tuple(eci2ecef_astropy(7e6, 0.0, 0.0, t))
assert xyz != tuple(eci2ecef_numpy(7e6, 0.0, 0.0, t))
"""
    )


def test_fallback_without_astropy():
    run(
        "import sys; sys.modules['astropy'] = None"
        + SETUP
        + """
args = (7e6, 0.0, 0.0, t)
assert pm.eci2ecef(*args) == pm.eci2ecef(*args, force_non_astropy=True)
pm.azel2radec(180.1, 80, 65, -148, t)
"""
    )
