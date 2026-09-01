"""Nutation in longitude and obliquity, and the obliquity itself.

IAU 1980 theory, implemented from the published series as tabulated in
Meeus, *Astronomical Algorithms* 2nd ed., ch. 22 — the five Delaunay
arguments and the periodic terms with coefficients at or above 0.0010 arcsec
in either component. The full table continues below that level; the
truncation error is bounded by the sum of the dropped coefficients (well
under 0.01 arcsec), and the MEASURED disagreement with Swiss Ephemeris
across 1948-2030 is stated and pinned in the test suite.

Why nutation is in the critical path at all: the tropical frame of date is
the TRUE equinox — nutation included — and so is the ayanamsa that turns it
sidereal. Confusing true with mean moves every longitude by up to ~17
arcsec — uniformly, plausibly, and on every chart at once. This module is
what makes the distinction computable.
"""

from __future__ import annotations

import math

__all__ = [
    "fundamental_arguments",
    "mean_obliquity",
    "nutation",
    "true_obliquity",
]

_ARCSEC = 1.0 / 3600.0


def _centuries_tt(jd_tt: float) -> float:
    return (jd_tt - 2451545.0) / 36525.0


def fundamental_arguments(
    jd_tt: float,
) -> tuple[float, float, float, float, float]:
    """The Delaunay arguments (D, M, M', F, Omega), degrees (Meeus ch. 22)."""
    t = _centuries_tt(jd_tt)
    d = 297.85036 + 445267.111480 * t - 0.0019142 * t * t + t ** 3 / 189474.0
    m = 357.52772 + 35999.050340 * t - 0.0001603 * t * t - t ** 3 / 300000.0
    mp = 134.96298 + 477198.867398 * t + 0.0086972 * t * t + t ** 3 / 56250.0
    f = 93.27191 + 483202.017538 * t - 0.0036825 * t * t + t ** 3 / 327270.0
    om = 125.04452 - 1934.136261 * t + 0.0020708 * t * t + t ** 3 / 450000.0
    return (d % 360.0, m % 360.0, mp % 360.0, f % 360.0, om % 360.0)


#: (D, M, M', F, Om, psi, psi_t, eps, eps_t): multiples of the arguments and
#: sine/cosine coefficients in units of 0.0001 arcsec, the *_t entries per
#: Julian century. Order follows the published table, largest first.
_TERMS = (
    (0, 0, 0, 0, 1, -171996.0, -174.2, 92025.0, 8.9),
    (-2, 0, 0, 2, 2, -13187.0, -1.6, 5736.0, -3.1),
    (0, 0, 0, 2, 2, -2274.0, -0.2, 977.0, -0.5),
    (0, 0, 0, 0, 2, 2062.0, 0.2, -895.0, 0.5),
    (0, 1, 0, 0, 0, 1426.0, -3.4, 54.0, -0.1),
    (0, 0, 1, 0, 0, 712.0, 0.1, -7.0, 0.0),
    (-2, 1, 0, 2, 2, -517.0, 1.2, 224.0, -0.6),
    (0, 0, 0, 2, 1, -386.0, -0.4, 200.0, 0.0),
    (0, 0, 1, 2, 2, -301.0, 0.0, 129.0, -0.1),
    (-2, -1, 0, 2, 2, 217.0, -0.5, -95.0, 0.3),
    (-2, 0, 1, 0, 0, -158.0, 0.0, 0.0, 0.0),
    (-2, 0, 0, 2, 1, 129.0, 0.1, -70.0, 0.0),
    (0, 0, -1, 2, 2, 123.0, 0.0, -53.0, 0.0),
    (2, 0, 0, 0, 0, 63.0, 0.0, 0.0, 0.0),
    (0, 0, 1, 0, 1, 63.0, 0.1, -33.0, 0.0),
    (2, 0, -1, 2, 2, -59.0, 0.0, 26.0, 0.0),
    (0, 0, -1, 0, 1, -58.0, -0.1, 32.0, 0.0),
    (0, 0, 1, 2, 1, -51.0, 0.0, 27.0, 0.0),
    (-2, 0, 2, 0, 0, 48.0, 0.0, 0.0, 0.0),
    (0, 0, -2, 2, 1, 46.0, 0.0, -24.0, 0.0),
    (2, 0, 0, 2, 2, -38.0, 0.0, 16.0, 0.0),
    (0, 0, 2, 2, 2, -31.0, 0.0, 13.0, 0.0),
    (0, 0, 2, 0, 0, 29.0, 0.0, 0.0, 0.0),
    (-2, 0, 1, 2, 2, 29.0, 0.0, -12.0, 0.0),
    (0, 0, 0, 2, 0, 26.0, 0.0, 0.0, 0.0),
    (-2, 0, 0, 2, 0, -22.0, 0.0, 0.0, 0.0),
    (0, 0, -1, 2, 1, 21.0, 0.0, -10.0, 0.0),
    (0, 2, 0, 0, 0, 17.0, -0.1, 0.0, 0.0),
    (2, 0, -1, 0, 1, 16.0, 0.0, -8.0, 0.0),
    (-2, 2, 0, 2, 2, -16.0, 0.1, 7.0, 0.0),
    (0, 1, 0, 0, 1, -15.0, 0.0, 9.0, 0.0),
    (-2, 0, 1, 0, 1, -13.0, 0.0, 7.0, 0.0),
    (0, -1, 0, 0, 1, -12.0, 0.0, 6.0, 0.0),
    (0, 0, 2, -2, 0, 11.0, 0.0, 0.0, 0.0),
)


def nutation(jd_tt: float) -> tuple[float, float]:
    """``(delta_psi, delta_epsilon)`` in DEGREES at *jd_tt*."""
    t = _centuries_tt(jd_tt)
    d, m, mp, f, om = (
        math.radians(a) for a in fundamental_arguments(jd_tt)
    )
    dpsi = 0.0
    deps = 0.0
    for kd, km, kmp, kf, kom, psi, psi_t, eps, eps_t in _TERMS:
        argument = kd * d + km * m + kmp * mp + kf * f + kom * om
        dpsi += (psi + psi_t * t) * math.sin(argument)
        deps += (eps + eps_t * t) * math.cos(argument)
    return dpsi * 1e-4 * _ARCSEC, deps * 1e-4 * _ARCSEC


def mean_obliquity(jd_tt: float) -> float:
    """Mean obliquity of the ecliptic, degrees (IAU 1980; Meeus 22.2)."""
    t = _centuries_tt(jd_tt)
    seconds = 84381.448 - 46.8150 * t - 0.00059 * t * t + 0.001813 * t ** 3
    return seconds * _ARCSEC


def true_obliquity(jd_tt: float) -> float:
    """Mean obliquity plus the nutation in obliquity, degrees."""
    return mean_obliquity(jd_tt) + nutation(jd_tt)[1]
