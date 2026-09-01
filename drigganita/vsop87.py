"""VSOP87D evaluation: heliocentric spherical coordinates of date.

The series (``_vsop87d.py``, generated from CDS VI/81) give each planet's
heliocentric longitude L, latitude B (radians) and radius R (au) referred to
the mean dynamical ecliptic and equinox OF DATE, as

    var = sum over powers alpha of  tau^alpha * sum of A*cos(B + C*tau)

with tau in Julian MILLENNIA of TT from J2000 — millennia, not centuries:
using centuries here is a silent factor-of-ten error in every rate term,
which the J2000 pin in the tests would catch as a slowly growing drift.
"""

from __future__ import annotations

import math

from drigganita._vsop87d import SERIES

__all__ = ["heliocentric"]

_TWO_PI = 2.0 * math.pi


def heliocentric(planet: str, jd_tt: float) -> tuple[float, float, float]:
    """``(L, B, R)`` for *planet* at *jd_tt* — radians, radians, au."""
    tau = (jd_tt - 2451545.0) / 365250.0
    values = []
    for variable in ("L", "B", "R"):
        total = 0.0
        for power, terms in SERIES[planet][variable].items():
            inner = 0.0
            for a, b, c in terms:
                inner += a * math.cos(b + c * tau)
            total += inner * tau ** power
        values.append(total)
    longitude, latitude, radius = values
    return longitude % _TWO_PI, latitude, radius
