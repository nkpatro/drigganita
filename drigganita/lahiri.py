"""The Lahiri / Chitrapaksha ayanāṁśa.

── WHAT LAHIRI *IS*, SO THE CODE READS AS THE DEFINITION ───────────────────

India's Calendar Reform Committee (1955) fixed the ayanāṁśa at 23°15′ for
the epoch 1956 March 21.0, and N. C. Lahiri's *Indian Ephemeris* refined the
anchor to **23°15′00.658″** — the constant the Indian Astronomical Ephemeris
carries to this day. Everything after that epoch is general precession: the
equinox drifts backwards along the ecliptic at ~50.29″ per year, and the
ayanāṁśa is simply how far it has drifted from the sidereal zero point.

So the model here is exactly three published pieces:

    anchor  23°15′00.658″ at JD 2435553.5, TRUE equinox of that date
    + accumulated general precession in longitude since the epoch
      (IAU 1976 / Lieske 1977 rates)
    + the nutation difference between then and now (our own IAU 1980 series)

Probed against Swiss Ephemeris before writing: their true-of-date Lahiri at
the epoch is 23.2502212° — the published anchor to within 0.14″ — and their
growth rate around it is 50.278″/yr, the general precession. The anchor is a
PUBLISHED constant, not a number read out of their code; the agreement is
the two implementations describing the same definition.

── MEAN vs TRUE, ONE MORE TIME ─────────────────────────────────────────────

The anchor is stated in the TRUE frame (nutation included), because that is
the frame charts are computed in. The MEAN series is derived by subtracting
our own nutation at the epoch once, then adding precession; the true value
at any date adds that date's nutation back. Getting this backwards moves
every chart by up to ~17″ — the same trap as everywhere else in this
programme, closed the same way: measured, then pinned in tests.
"""

from __future__ import annotations

from drigganita.deltat import delta_t_seconds
from drigganita.nutation import nutation

__all__ = ["lahiri_mean", "lahiri_true"]

_ARCSEC = 1.0 / 3600.0

#: The Calendar Reform Committee epoch: 1956 March 21.0. Treated as TT — at
#: 1956's delta-T (~31 s) the precession accrued in the difference is five
#: hundred-thousandths of an arcsecond, far below every stated tolerance.
_EPOCH_JD = 2435553.5

#: Lahiri's refined anchor, true equinox of the epoch date.
_ANCHOR_TRUE = 23.0 + 15.0 / 60.0 + 0.658 / 3600.0

#: The anchor restated for the MEAN equinox: the published value minus the
#: nutation in longitude at the epoch, computed once from our own series.
_ANCHOR_MEAN = _ANCHOR_TRUE - nutation(_EPOCH_JD)[0]


def _accumulated_precession(jd_tt: float) -> float:
    """General precession in longitude from the epoch to *jd_tt*, degrees.

    IAU 1976 rates (Lieske 1977), the accumulated form: with T the epoch in
    Julian centuries from J2000 and t the interval in Julian centuries,

        p_A = (5029.0966 + 2.22226 T - 0.000042 T^2) t
              + (1.11113 - 0.000042 T) t^2 - 0.000006 t^3   [arcsec]

    Swiss uses a newer precession theory (Vondrák 2011); across 1948-2030
    the two accumulate a difference measured in hundredths of an arcsecond,
    which the tests state and pin rather than hide.
    """
    epoch_t = (_EPOCH_JD - 2451545.0) / 36525.0
    interval = (jd_tt - _EPOCH_JD) / 36525.0
    seconds = (
        (5029.0966 + 2.22226 * epoch_t - 0.000042 * epoch_t * epoch_t)
        * interval
        + (1.11113 - 0.000042 * epoch_t) * interval * interval
        - 0.000006 * interval ** 3
    )
    return seconds * _ARCSEC


def lahiri_mean(jd_ut: float) -> float:
    """The MEAN Lahiri ayanāṁśa — the value a chart displays."""
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    return _ANCHOR_MEAN + _accumulated_precession(jd_tt)


def lahiri_true(jd_ut: float) -> float:
    """The TRUE Lahiri ayanāṁśa — what sidereal derivation subtracts.

    Mean plus the nutation in longitude of the date — the value
    consistent with the true-of-date frame ``apparent_longitude`` returns.
    """
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    return lahiri_mean(jd_ut) + nutation(jd_tt)[0]
