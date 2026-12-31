"""Deferred detection of the optional Astropy package.

Importing Astropy is slow, so it's only imported when first needed.
"""

from __future__ import annotations

from functools import lru_cache

__all__ = ["have_astropy"]


@lru_cache(maxsize=None)
def have_astropy() -> bool:
    """True if Astropy can be imported. The first call imports it."""

    try:
        import astropy.coordinates  # noqa: F401
        import astropy.time  # noqa: F401
        import astropy.units  # noqa: F401
    except ImportError:
        return False

    return True
