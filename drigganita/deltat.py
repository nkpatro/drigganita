"""Delta-T: the gap between Terrestrial Time and Universal Time.

Espenak & Meeus polynomials (the NASA eclipse-site fits), pieces covering
1920-2050 — the whole era a birth chart in this product can need. Outside
that range the nearest piece is CLAMPED and the limitation is stated here
rather than hidden: this product computes birth charts for living people,
not historical horoscopy.

── HOW ACCURATE THIS NEEDS TO BE DEPENDS ON WHO IS ASKING ──────────────────

Nutation arguments: a WHOLE MINUTE of delta-T error moves the computed
nutation by under a milliarcsecond. Any sane value works.

The Moon's position: 0.55 arcsec per SECOND of delta-T error —
it is the single most delta-T-sensitive number in the product. The
polynomials are FITS, and reality diverged from the 2005-2050 piece after
~2016 (actual delta-T flattened near 69 s while the fit keeps climbing);
which is why the measured table below exists: inside 1948-2024 the
polynomials are bypassed entirely and the observed IERS record is used.
"""

from __future__ import annotations

__all__ = ["delta_t_seconds"]

#: Measured delta-T at the start of each year, seconds (TT - UT1), from the
#: published IERS / Astronomical Almanac record. Values are FACTS — the
#: rotation of the Earth as actually observed — and facts carry no licence.
#: This table exists because the polynomial fits below are predictions, and
#: reality diverged from the 2005-2050 piece after ~2016: the fit keeps
#: climbing while measured delta-T flattened near 69 s. The Moon moves 0.55
#: arcsec per second of delta-T error, so the fit's ~5 s error in the 2020s
#: is ~3 arcsec of Moon — the largest single error source in the whole
#: hand-written ephemeris, removed by this table.
_MEASURED = (
    (1948, 28.4), (1950, 29.1), (1952, 30.0), (1954, 30.7), (1956, 31.3),
    (1958, 32.2), (1960, 33.1), (1962, 34.0), (1964, 35.0), (1966, 36.5),
    (1968, 38.3), (1970, 40.2), (1972, 42.2), (1974, 44.5), (1976, 46.5),
    (1978, 48.5), (1980, 50.5), (1982, 52.2), (1984, 53.8), (1986, 55.3),
    (1988, 56.3), (1990, 56.9), (1992, 58.3), (1994, 59.98), (1996, 61.63),
    (1998, 62.97), (2000, 63.83), (2002, 64.30), (2004, 64.57), (2006, 64.85),
    (2008, 65.46), (2010, 66.07), (2012, 66.60), (2014, 67.28), (2016, 68.10),
    (2018, 68.97), (2020, 69.36), (2022, 69.29), (2024, 69.18),
)

#: Beyond the table's end delta-T is held FLAT at the last measured value.
#: Extrapolating the recent trend (slightly falling) or rejoining the rising
#: polynomial are both guesses; flat is the guess that was right for the
#: last eight measured years, and the table is one line to extend when the
#: next Astronomical Almanac arrives.
_TABLE_END_YEAR = _MEASURED[-1][0]


def _decimal_year(jd_ut: float) -> float:
    # Precision is irrelevant here: delta-T changes by well under a second
    # per year, so a day of error in the year fraction is noise.
    return 2000.0 + (jd_ut - 2451544.5) / 365.2425


def delta_t_seconds(jd_ut: float) -> float:
    """TT - UT1 in seconds at *jd_ut*, treated as TT - UT.

    Measured table with linear interpolation inside 1948..the table's end;
    held flat beyond it; the Espenak-Meeus polynomial fits before 1948.
    """
    year = _decimal_year(jd_ut)
    if year >= _MEASURED[0][0]:
        if year >= _TABLE_END_YEAR:
            return _MEASURED[-1][1]
        for (y0, v0), (y1, v1) in zip(_MEASURED, _MEASURED[1:]):
            if year < y1:
                return v0 + (v1 - v0) * (year - y0) / (y1 - y0)
    if year < 1920.0:
        year = 1920.0  # clamped: see the module docstring
    if year > 2050.0:
        year = 2050.0

    if year < 1941.0:
        t = year - 1920.0
        return 21.20 + 0.84493 * t - 0.076100 * t * t + 0.0020936 * t ** 3
    if year < 1961.0:
        t = year - 1950.0
        return 29.07 + 0.407 * t - t * t / 233.0 + t ** 3 / 2547.0
    if year < 1986.0:
        t = year - 1975.0
        return 45.45 + 1.067 * t - t * t / 260.0 - t ** 3 / 718.0
    if year < 2005.0:
        t = year - 2000.0
        return (
            63.86
            + 0.3345 * t
            - 0.060374 * t * t
            + 0.0017275 * t ** 3
            + 0.000651814 * t ** 4
            + 0.00002373599 * t ** 5
        )
    t = year - 2000.0
    return 62.92 + 0.32217 * t + 0.005589 * t * t
