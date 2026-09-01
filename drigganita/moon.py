"""The Moon's geocentric longitude from ELP2000-82B.

Evaluates the ingested series (``_elp2000.py``, generated from CDS VI/79):
the main problem in the four Delaunay arguments, plus the perturbation
families — planetary tables 1 and 2, Earth figure, and their t-proportional
Poisson companions. The result is the geocentric lunar longitude on the MEAN
ecliptic and equinox of date; the caller adds nutation for true-of-date.

── THE ARGUMENTS ARE THE THEORY'S OWN FITS ─────────────────────────────────

The Delaunay polynomials below are Chapront's, as published (they are the
ones Meeus prints in ch. 47, which is itself an abridgement of this same
theory). They are NOT interchangeable with the coarser nutation-series
arguments in ``nutation.py``: the main elliptic term is 22639.55 arcsec, so
an argument error of one arcsecond costs a tenth of an arcsecond of Moon —
the two sets agree only to a few arcseconds in l over this era.

t is Julian centuries of TT from J2000 throughout.
"""

from __future__ import annotations

import math

from drigganita._elp2000 import ARG_ORDER, MAIN_LONGITUDE, PERTURBATIONS

__all__ = ["mean_longitude_of_date"]

_ARCSEC_DEG = 1.0 / 3600.0

#: General precession in longitude, linear rate — enters only the zeta
#: argument of the Earth-figure family, whose largest term is 7 arcsec, so
#: the linear rate is orders beyond sufficient.
_PRECESSION_DEG_PER_CY = 5029.0966 / 3600.0

#: J2000 mean longitudes of the planets, degrees, matching the rates the
#: build script verified the files' period columns against.
_PLANET_EPOCH = {
    "Me": 252.25090552, "V": 181.97980085, "T": 100.46645683,
    "Ma": 355.43299958, "J": 34.35151874, "S": 50.07744430,
    "U": 314.05500511, "N": 304.34866548,
}
_PLANET_RATE = {
    "Me": 149472.6746358, "V": 58517.8156748, "T": 35999.3728521,
    "Ma": 19140.2993313, "J": 3034.9056746, "S": 1222.1137940,
    "U": 428.4669983, "N": 218.4862002,
}


def _arguments(t: float) -> dict[str, float]:
    """Every argument the series reference, in degrees."""
    w1 = (
        218.3164477 + 481267.88123421 * t - 0.0015786 * t * t
        + t ** 3 / 538841.0 - t ** 4 / 65194000.0
    )
    args = {
        "D": 297.8501921 + 445267.1114034 * t - 0.0018819 * t * t
        + t ** 3 / 545868.0 - t ** 4 / 113065000.0,
        "lp": 357.5291092 + 35999.0502909 * t - 0.0001536 * t * t
        + t ** 3 / 24490000.0,
        "l": 134.9633964 + 477198.8675055 * t + 0.0087414 * t * t
        + t ** 3 / 69699.0 - t ** 4 / 14712000.0,
        "F": 93.2720950 + 483202.0175233 * t - 0.0036539 * t * t
        - t ** 3 / 3526000.0 + t ** 4 / 863310000.0,
        "zeta": w1 + _PRECESSION_DEG_PER_CY * t,
        "_w1": w1,
    }
    for name in _PLANET_EPOCH:
        args[name] = _PLANET_EPOCH[name] + _PLANET_RATE[name] * t
    return args


def mean_longitude_of_date(jd_tt: float) -> float:
    """Geocentric lunar longitude, MEAN ecliptic and equinox of date, degrees."""
    t = (jd_tt - 2451545.0) / 36525.0
    args = _arguments(t)

    d = math.radians(args["D"])
    lp = math.radians(args["lp"])
    l = math.radians(args["l"])
    f = math.radians(args["F"])
    total_arcsec = 0.0
    for kd, klp, kl, kf, amplitude in MAIN_LONGITUDE:
        total_arcsec += amplitude * math.sin(
            kd * d + klp * lp + kl * l + kf * f
        )

    arg_radians = [math.radians(args[name]) for name in ARG_ORDER]
    for kvec, phase, amplitude, t_power in PERTURBATIONS:
        angle = math.radians(phase)
        for k, arg in zip(kvec, arg_radians):
            if k:
                angle += k * arg
        term = amplitude * math.sin(angle)
        if t_power:
            term *= t ** t_power
        total_arcsec += term

    return (args["_w1"] + total_arcsec * _ARCSEC_DEG) % 360.0
