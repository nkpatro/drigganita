"""Apparent geocentric longitudes: the top of the chain.

Everything upstream is geometry from the published theories; this module is
the chain that turns it into what an observer's frame actually contains —
the same frame the Horizons corpus was fetched in (true equinox of date,
light-time and aberration applied), so the reference comparison in the
test suite is like against like.

── THE CHAIN, AND WHY EACH LINK EXISTS ─────────────────────────────────────

Planets:  VSOP87D heliocentric of planet and Earth -> geocentric vector ->
          LIGHT-TIME (the planet is seen where it was tau ago; one
          re-evaluation converges to microarcseconds) -> ANNUAL ABERRATION
          (the observer moves; applied vectorially with Earth's velocity
          from a central difference) -> mean-of-date longitude ->
          + nutation -> true of date.

Sun:      the same code with the Sun sitting at the origin — light-time
          then contributes nothing (the source does not move in this frame)
          and the vector aberration reproduces the classical -20.5 arcsec.

Moon:     ELP2000-82B is already geocentric. Light-time (the Moon moves
          0.7 arcsec in the 1.3 light-seconds) is applied by evaluating at
          t - tau; the observer-motion aberration largely cancels for a
          body co-moving with the Earth and is left out. That choice is
          MEASURED, not argued: the Horizons comparison is the arbiter,
          and the module records what the measurement said.

Rahu:     the mean node is a convention — the same defining polynomial the
          reference corpus uses, plus nutation. Ketu stays derived.
"""

from __future__ import annotations

import math

from drigganita.deltat import delta_t_seconds
from drigganita.moon import mean_longitude_of_date
from drigganita.nutation import nutation
from drigganita.vsop87 import heliocentric

__all__ = ["apparent_longitude", "apparent_longitude_and_speed"]

#: Speed of light in au per day.
_C_AU_PER_DAY = 173.144632674

#: Step for velocity/speed central differences, days. Small enough that the
#: curvature error is ~1e-5 deg/day even for Mercury at station — an order
#: below the tightest station margin in the corpus.
_H = 0.02

_PLANETS = ("mercury", "venus", "mars", "jupiter", "saturn")


def _rectangular(planet: str, jd_tt: float) -> tuple[float, float, float]:
    longitude, latitude, radius = heliocentric(planet, jd_tt)
    cos_b = math.cos(latitude)
    return (
        radius * cos_b * math.cos(longitude),
        radius * cos_b * math.sin(longitude),
        radius * math.sin(latitude),
    )


def _earth_velocity(jd_tt: float) -> tuple[float, float, float]:
    x1, y1, z1 = _rectangular("earth", jd_tt - _H)
    x2, y2, z2 = _rectangular("earth", jd_tt + _H)
    return ((x2 - x1) / (2 * _H), (y2 - y1) / (2 * _H), (z2 - z1) / (2 * _H))


def _mean_longitude_planet(body: str, jd_tt: float) -> float:
    """Apparent-minus-nutation longitude of a planet or the Sun, degrees."""
    ex, ey, ez = _rectangular("earth", jd_tt)

    if body == "sun":
        # The Sun sits at the origin of the heliocentric frame: no
        # light-time displacement, aberration only.
        ux, uy, uz = -ex, -ey, -ez
    else:
        px, py, pz = _rectangular(body, jd_tt)
        ux, uy, uz = px - ex, py - ey, pz - ez
        # One light-time iteration: re-evaluate the planet where it was
        # when the light left. A second pass moves the answer by less than
        # a microarcsecond at these distances.
        tau = math.sqrt(ux * ux + uy * uy + uz * uz) / _C_AU_PER_DAY
        px, py, pz = _rectangular(body, jd_tt - tau)
        ux, uy, uz = px - ex, py - ey, pz - ez

    # Annual aberration, vectorially: the received direction is displaced
    # by the observer's velocity over the light that carries it.
    vx, vy, vz = _earth_velocity(jd_tt)
    distance = math.sqrt(ux * ux + uy * uy + uz * uz)
    ux += vx / _C_AU_PER_DAY * distance
    uy += vy / _C_AU_PER_DAY * distance
    uz += vz / _C_AU_PER_DAY * distance

    return math.degrees(math.atan2(uy, ux)) % 360.0


def _mean_longitude_moon(jd_tt: float) -> float:
    # Light-time: the Moon is seen where it was ~1.28 light-seconds ago,
    # which at 0.55 arcsec/s of lunar motion is 0.70 arcsec — evaluated by
    # stepping the series back by tau. The observer-motion (annual)
    # aberration nearly cancels for a body orbiting WITH the Earth and is
    # omitted; the Horizons measurement across all 336 corpus instants is
    # what validated the choice.
    tau_days = 1.28 / 86400.0
    return mean_longitude_of_date(jd_tt - tau_days)


def _mean_node(jd_tt: float) -> float:
    """Meeus ch. 47 mean-node polynomial — the corpus's own convention."""
    t = (jd_tt - 2451545.0) / 36525.0
    return (
        125.0445479
        - 1934.1362891 * t
        + 0.0020754 * t * t
        + t ** 3 / 467441.0
        - t ** 4 / 60616000.0
    ) % 360.0


def apparent_longitude(jd_ut: float, body: str) -> float:
    """True-of-date apparent geocentric longitude of *body*, degrees."""
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    if body == "moon":
        mean = _mean_longitude_moon(jd_tt)
    elif body == "mean_node":
        mean = _mean_node(jd_tt)
    elif body == "sun" or body in _PLANETS:
        mean = _mean_longitude_planet(body, jd_tt)
    else:
        raise ValueError(f"unknown body {body!r}")
    dpsi, _deps = nutation(jd_tt)
    return (mean + dpsi) % 360.0


def apparent_longitude_and_speed(jd_ut: float, body: str) -> tuple[float, float]:
    """``(longitude, speed)`` — degrees and degrees per day, signed."""
    longitude = apparent_longitude(jd_ut, body)
    before = apparent_longitude(jd_ut - _H, body)
    after = apparent_longitude(jd_ut + _H, body)
    # Unwrap across 0/360 before differencing.
    speed = ((after - before + 180.0) % 360.0 - 180.0) / (2.0 * _H)
    return longitude, speed
