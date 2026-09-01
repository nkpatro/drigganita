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

── MEAN vs TRUE ────────────────────────────────────────────────────────────

The anchor is stated in the TRUE frame (nutation included) — measured: it
matches a true-frame value to 0.14″ and a mean-frame one to 16″. The mean
series subtracts the epoch's nutation once; the true value at any date adds
that date's nutation back. Getting this backwards moves every chart by up to
~17″, uniformly and plausibly.

The machinery lives in :mod:`drigganita.ayanamsa`, which a second system
(Raman) now shares; these two functions are Lahiri's entry in that registry,
kept as named functions because they are this library's most-used API.
"""

from __future__ import annotations

from drigganita.ayanamsa import ayanamsa_mean, ayanamsa_true

__all__ = ["lahiri_mean", "lahiri_true"]


def lahiri_mean(jd_ut: float) -> float:
    """The MEAN Lahiri ayanāṁśa — the value a chart displays."""
    return ayanamsa_mean(jd_ut, "lahiri")


def lahiri_true(jd_ut: float) -> float:
    """The TRUE Lahiri ayanāṁśa — what sidereal derivation subtracts."""
    return ayanamsa_true(jd_ut, "lahiri")
