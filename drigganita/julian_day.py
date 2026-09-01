"""Julian Day from a calendar instant.

Meeus, *Astronomical Algorithms* 2nd ed., ch. 7. The calendar is PROLEPTIC
GREGORIAN throughout: the input is a :class:`datetime.datetime`, and that is
what Python's datetime is — there is no Julian-calendar branch because no
caller can express a Julian-calendar date. (Swiss's ``julday`` defaults to
the Gregorian flag, so the two agree on every representable input.)

A Julian Day begins at NOON: JD x.5 is midnight. The half-day offset is the
classic way to get this wrong, and the reason the tests pin the two known
anchors (J2000.0 = JD 2451545.0 at 2000-01-01 12:00 UT, and the Gregorian
epoch) rather than trusting round-trips alone.
"""

from __future__ import annotations

from datetime import datetime

__all__ = ["julian_day", "julian_day_ymd"]


def julian_day_ymd(year: int, month: int, day: int, hours: float) -> float:
    """Julian Day for a proleptic-Gregorian calendar date and UT hours."""
    if month <= 2:
        year -= 1
        month += 12
    century = year // 100
    leap_correction = 2 - century + century // 4
    return (
        int(365.25 * (year + 4716))
        + int(30.6001 * (month + 1))
        + day
        + leap_correction
        - 1524.5
        + hours / 24.0
    )


def julian_day(universal: datetime) -> float:
    """Julian Day for a naive UTC *datetime*."""
    hours = (
        universal.hour
        + universal.minute / 60.0
        + universal.second / 3600.0
        + universal.microsecond / 3_600_000_000.0
    )
    return julian_day_ymd(universal.year, universal.month, universal.day, hours)
