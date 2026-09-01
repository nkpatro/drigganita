"""Drigganita — a Vedic (sidereal) ephemeris verified against NASA JPL Horizons.

*Dṛg-gaṇita*: "computation that agrees with what is seen" — the classical
name for an ephemeris held to the observed sky rather than to a treatise.
This library holds itself to that standard the modern way: every apparent
longitude it computes is tested against a committed corpus of positions from
NASA's JPL Horizons service, with per-body error bounds that were measured,
not chosen.

Pure Python, zero runtime dependencies, no data files to download. The
planetary theory is VSOP87D (Bretagnon & Francou), the lunar theory is
ELP2000-82B (Chapront-Touzé & Chapront), nutation is IAU 1980, delta-T is
the measured IERS record, and the Lahiri ayanāṁśa is computed from its own
published definition — the Calendar Reform Committee anchor of 1956.

Quick start::

    from datetime import datetime
    from drigganita import julian_day, apparent_longitude, lahiri_true

    jd = julian_day(datetime(1990, 6, 15, 5, 0))     # UT
    tropical = apparent_longitude(jd, "moon")         # true equinox of date
    sidereal = (tropical - lahiri_true(jd)) % 360.0   # Lahiri sidereal

Ayanāṁśa systems: ``lahiri`` (the default, and the Government of India
standard) and ``raman``, each computed from its own published anchor —
``ayanamsa_true(jd, "raman")``. ``systems()`` lists them.

Bodies: ``"sun"``, ``"moon"``, ``"mercury"``, ``"venus"``, ``"mars"``,
``"jupiter"``, ``"saturn"``, ``"mean_node"`` (Rahu; Ketu is by definition
Rahu + 180°, which is why it is never computed).
"""

from drigganita.ascendant import (
    apparent_sidereal_time,
    mean_sidereal_time,
    tropical_ascendant,
)
from drigganita.ayanamsa import (
    SYSTEMS,
    ayanamsa_mean,
    ayanamsa_true,
    systems,
)
from drigganita.deltat import delta_t_seconds
from drigganita.julian_day import julian_day, julian_day_ymd
from drigganita.lahiri import lahiri_mean, lahiri_true
from drigganita.nutation import mean_obliquity, nutation, true_obliquity
from drigganita.positions import (
    apparent_longitude,
    apparent_longitude_and_speed,
)

__version__ = "0.1.0"

__all__ = [
    "SYSTEMS",
    "__version__",
    "ayanamsa_mean",
    "ayanamsa_true",
    "apparent_longitude",
    "apparent_longitude_and_speed",
    "apparent_sidereal_time",
    "delta_t_seconds",
    "julian_day",
    "julian_day_ymd",
    "lahiri_mean",
    "lahiri_true",
    "mean_obliquity",
    "mean_sidereal_time",
    "nutation",
    "tropical_ascendant",
    "systems",
    "true_obliquity",
]
