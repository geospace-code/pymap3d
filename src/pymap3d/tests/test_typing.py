"""Annotations are public, since the package ships py.typed.

The functions starting with an underscore are not run. Mypy checks that they are valid,
so that type checkers accept both scalars and arrays in user code.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING

import pymap3d as pm
import pymap3d.haversine
import pymap3d.lox
import pymap3d.vincenty

if TYPE_CHECKING:
    import numpy as np
    import numpy.typing as npt


def test_py_typed_installed():
    assert (Path(pm.__file__).parent / "py.typed").is_file()


def _accepts_arrays(
    a: npt.NDArray[np.float64], f: npt.NDArray[np.float32], i: npt.NDArray[np.int32], t: datetime
) -> None:
    pm.geodetic2ecef(a, f, i)
    pm.ecef2geodetic(a, a, a)
    pm.ecef2enu(a, a, a, 1, 2.0, 3.0)
    pm.enu2aer(a, a, a)
    pm.aer2ecef(a, a, a, 1.0, 2.0, 3.0)
    pm.geodetic2ned(a, a, a, 1.0, 2.0, 3.0)
    pm.enu2dca(a, a, a, 1.0)
    pm.eci2ecef(a, a, a, t)
    pm.eci2geodetic(a, a, a, t)
    pm.azel2radec(a, a, 1.0, 2.0, t)
    pm.datetime2sidereal(t, a)
    pm.geodetic2spherical(a, a, a)
    pm.geodetic2geocentric(a, 0.0)
    pm.geodetic2isometric(a)
    pm.geodetic2nvector(a, a)
    pymap3d.haversine.anglesep_meeus(a, a, a, a).shape
    pymap3d.lox.loxodrome_inverse(a, a, a, a)
    pymap3d.vincenty.vdist(a, a, a, a)


def _accepts_scalars(x: np.float64, t: datetime) -> None:
    pm.geodetic2ecef(1, 2.0, x)
    pm.ecef2enu(1, 2, 3, 4, 5, x)
    pm.datetime2sidereal("2020-01-01T00:00:00", 0.0)
    pm.eci2geodetic(1.0, 2.0, 3.0, t)
    pm.geodetic2isometric(45.0)
    pm.geodetic2authalic(45.0)
    pymap3d.lox.loxodrome_inverse(1, 2, 3.0, x)
    pymap3d.lox.loxodrome_direct(1, 2, 3.0, x)
