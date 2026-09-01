"""Sidereal time and the tropical ascendant.

Whole-sign houses need one output — the ascendant — so the cusps are never
computed — the "house
system" reduces to a single point of spherical trigonometry: where the
ecliptic crosses the eastern horizon.

The chain, each link from published theory::

    JD (UT) -- Meeus 12.4 --> mean sidereal time at Greenwich
            +  equation of the equinoxes (nutation module)
            +  geographic longitude (east positive)
            -- RAMC -- one arctangent against the true obliquity --> lagna

── THE POLAR CASE, DISCOVERED THE SAME DAY IT WAS STATED ───────────────────

Above the polar circles the ecliptic's angle to the horizon can invert, and
the bare arctangent then returns the SETTING point: the frozen baseline's
Tromsø charts (69.6 N) came back exactly 180 degrees off while every
sub-polar place agreed to under two arcseconds. The formula therefore does
not trust its own quadrant convention: it computes the candidate's hour
angle and flips 180 degrees unless the point is genuinely on the rising
side. That selector is pure geometry, needs no reference implementation,
and is what the structural test in the suite checks.
"""

from __future__ import annotations

import math

from drigganita.deltat import delta_t_seconds
from drigganita.nutation import mean_obliquity, nutation, true_obliquity

__all__ = [
    "apparent_sidereal_time",
    "mean_sidereal_time",
    "tropical_ascendant",
]


def mean_sidereal_time(jd_ut: float) -> float:
    """Mean sidereal time at Greenwich, degrees (Meeus 12.4)."""
    t = (jd_ut - 2451545.0) / 36525.0
    theta = (
        280.46061837
        + 360.98564736629 * (jd_ut - 2451545.0)
        + 0.000387933 * t * t
        - t ** 3 / 38710000.0
    )
    return theta % 360.0


def apparent_sidereal_time(jd_ut: float) -> float:
    """Apparent sidereal time at Greenwich: mean + equation of equinoxes.

    The equation of the equinoxes is the nutation in longitude projected
    onto the equator. Nutation's arguments want TT — hence delta-T — but a
    whole minute of delta-T error moves them under a milliarcsecond, so the
    polynomial delta-T model is ample here even where the Moon would need
    the measured table.
    """
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    dpsi, _deps = nutation(jd_tt)
    equation = dpsi * math.cos(math.radians(mean_obliquity(jd_tt)))
    return (mean_sidereal_time(jd_ut) + equation) % 360.0


def tropical_ascendant(
    jd_ut: float, latitude: float, longitude: float
) -> float:
    """The tropical (true-of-date) ascendant, degrees in [0, 360).

    *longitude* is geographic, east positive.
    """
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    ramc = math.radians((apparent_sidereal_time(jd_ut) + longitude) % 360.0)
    epsilon = math.radians(true_obliquity(jd_tt))
    phi = math.radians(latitude)

    # Where the ecliptic meets the EASTERN horizon (the horizon-ecliptic
    # relations of Meeus ch. 14, solved for the rising point):
    #
    #   tan(lambda) = cos(RAMC) / -(sin(RAMC)*cos(eps) + tan(phi)*sin(eps))
    #
    # atan2 keeps the quadrant, and the argument SIGNS are what select the
    # rising point over the setting one: the first draft negated both, which
    # is the same tangent — and returned the DESCENDANT, uniformly 180 deg
    # off at every latitude and longitude tried. The convention is not taken
    # on faith: tests/test_astro_own.py holds this equal to the previous
    # implementation across the corpus era, both hemispheres, east and west.
    ascendant = math.atan2(
        math.cos(ramc),
        -(
            math.sin(ramc) * math.cos(epsilon)
            + math.tan(phi) * math.sin(epsilon)
        ),
    )
    result = math.degrees(ascendant) % 360.0

    # The RISING selector. The two ecliptic-horizon intersections satisfy
    # the same tangent; at ordinary latitudes the quadrant convention above
    # picks the eastern one, but past the polar circles the geometry can
    # invert and hand back the setting point — the Tromsø charts arrived
    # exactly 180 degrees off. A rising point's hour angle (RAMC minus its
    # right ascension) lies in (-180, 0); if the candidate's does not, the
    # OTHER intersection is the ascendant.
    lam = math.radians(result)
    ra = math.atan2(math.sin(lam) * math.cos(epsilon), math.cos(lam))
    hour_angle = (math.degrees(ramc - ra) + 540.0) % 360.0 - 180.0
    if hour_angle > 0.0:
        result = (result + 180.0) % 360.0
    return result
