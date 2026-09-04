"""Ayanāṁśa systems: anchored definitions, evaluated from published constants.

An ayanāṁśa is the angle between the tropical and sidereal zero points, so
``sidereal = tropical − ayanāṁśa(jd)``. Every system in this module is
defined the way its own literature defines it — **a stated value at a stated
epoch, plus accumulated general precession** — and nothing here is
calibrated against another implementation.

── WHY EPOCH CONSTANTS AND NOT "ZERO YEARS" ────────────────────────────────

Popular descriptions give each system a year in which the ayanāṁśa was zero:
285 CE for Lahiri, 291 CE for Krishnamurti, 397 CE for Raman. Those are
**rounded restatements**, not the definitions, and using them produces
visibly different systems. Measured against a mature implementation of the
same three systems:

    definition used                  disagreement
    Raman from "zero at 397 CE"       349.7 arcsec
    Raman from 21°00′50″ at 1900.0      1.084 arcsec

A pada is 12000 arcsec, so 350″ is 3 % of one — small, but ten times larger
than anything else in this library and entirely avoidable. The epoch
constants are therefore what this module implements.

── "KRISHNAMURTI" NAMES AT LEAST THREE DIFFERENT SYSTEMS ───────────────────

This one cost a wrong answer before it cost a right one, so it is written
down. Values circulating for the KP ayanāṁśa at 1900 January 1.0, and the
zero epoch each implies under the precession below:

    22°21′49″   →  292.7 CE    "KRISHNAMURTI" in one widely used library
    22°22′16″   →  292.1 CE    published as **New KP**
    22°22′58″   →  291.3 CE    published as **KP-Old** — what this module has
    22°23′02″   →  291.2 CE    that library's KRISHNAMURTI_VP291 mode
    22°27′      →  286.5 CE    "KP straight-line", a constant-rate restatement

Five arcminutes apart, end to end. **Do not identify a variant by the name a
library gives its mode.** The mode called plainly "KRISHNAMURTI" there is
*not* KP-Old; it sits nearest New KP. The mode that matches KP-Old is the one
named for the 291 CE vernal point, and the agreement is 3.7″.

That is also the corroboration for the constant this module ships: the
published KP-Old figure and an independently derived implementation, arrived
at separately, imply the same zero epoch to a tenth of a year. The remaining
~15″ between "zero at 291 CE" computed here and the tabulated 1900 value is
Newcomb's precession against IAU 1976 over sixteen centuries — which is why
the anchor is the tabulated value and not the zero year.

── THE FRAME OF AN ANCHOR IS PART OF THE ANCHOR ────────────────────────────

Two systems, two conventions, and getting it wrong costs the nutation of the
epoch date — up to 17 arcsec:

* **Lahiri**'s 23°15′00.658″ at 1956 March 21.0 is stated for the **true**
  equinox of that date. (Measured: it matches a true-frame value to 0.14″,
  and a mean-frame one to 16″.)
* **Raman**'s 21°00′50″ at 1900 January 1.0 is stated for the **mean**
  equinox. (Measured: 1.2″ against mean, 18.7″ against true.)

:class:`System` therefore records which frame its anchor is in, and the mean
series is normalised to a common footing before precession is applied.

Systems are added by appending one :class:`System` — see
``ayanamsa.SYSTEMS``.
"""

from __future__ import annotations

from typing import Dict, NamedTuple, Tuple

from drigganita.deltat import delta_t_seconds
from drigganita.nutation import nutation

__all__ = [
    "SYSTEMS",
    "System",
    "ayanamsa_mean",
    "ayanamsa_true",
    "systems",
]

_ARCSEC = 1.0 / 3600.0


class System(NamedTuple):
    """One ayanāṁśa, as its own literature defines it."""

    #: Registry key, e.g. ``"lahiri"``.
    key: str
    #: Human name for display.
    name: str
    #: Epoch the anchor is stated at, as a Julian Day (TT).
    epoch_jd: float
    #: The anchor value in degrees.
    anchor: float
    #: ``True`` when :attr:`anchor` is stated for the TRUE equinox of the
    #: epoch date (nutation included), ``False`` for the mean equinox.
    anchor_is_true: bool
    #: Where the constant comes from, for anyone auditing it later.
    source: str


#: 1956 March 21.0 — the Indian Calendar Reform Committee epoch.
_LAHIRI_EPOCH_JD = 2435553.5
#: 1900 January 1.0. Shared by Raman and Krishnamurti, which is a coincidence
#: of astronomical bookkeeping rather than a relationship between them: 1900.0
#: is where early-twentieth-century tables were computed.
_RAMAN_EPOCH_JD = 2415020.5
_KRISHNAMURTI_EPOCH_JD = 2415020.5

SYSTEMS: Tuple[System, ...] = (
    System(
        key="lahiri",
        name="Lahiri / Chitrapaksha",
        epoch_jd=_LAHIRI_EPOCH_JD,
        anchor=23.0 + 15.0 / 60.0 + 0.658 / 3600.0,
        anchor_is_true=True,
        source=(
            "N. C. Lahiri's refinement of the Indian Calendar Reform "
            "Committee (1955) value, 23°15′00.658″ at 1956 March 21.0, as "
            "carried by the Indian Astronomical Ephemeris"
        ),
    ),
    System(
        key="raman",
        name="Raman",
        epoch_jd=_RAMAN_EPOCH_JD,
        anchor=21.0 + 50.0 / 3600.0,
        anchor_is_true=False,
        source=(
            "B. V. Raman's ayanāṁśa, 21°00′50″ at 1900 January 1.0, as "
            "given throughout his published works"
        ),
    ),
    System(
        key="krishnamurti",
        name="Krishnamurti (KP-Old)",
        epoch_jd=_KRISHNAMURTI_EPOCH_JD,
        anchor=22.0 + 22.0 / 60.0 + 58.0 / 3600.0,
        anchor_is_true=False,
        source=(
            "K. S. Krishnamurti's ayanāṁśa, KP-OLD variant: 22°22′58″ at "
            "1900 January 1.0, tabulated from KP's stated zero epoch of "
            "291 CE propagated with Newcomb's precession. Corroborated "
            "rather than taken on trust — this anchor implies a zero epoch "
            "of 291.3 CE under the IAU 1976 precession used here, and an "
            "independently derived implementation anchored on the same "
            "stated epoch agrees to 3.7″."
        ),
    ),
)

_BY_KEY: Dict[str, System] = {s.key: s for s in SYSTEMS}


def systems() -> Tuple[str, ...]:
    """The registered system keys."""
    return tuple(s.key for s in SYSTEMS)


def get(key: str) -> System:
    """The :class:`System` called *key*, or a KeyError naming what exists."""
    try:
        return _BY_KEY[key]
    except KeyError:
        raise KeyError(
            f"unknown ayanamsa system {key!r}; registered: "
            f"{', '.join(systems())}"
        ) from None


def _accumulated_precession(jd_tt: float, epoch_jd: float) -> float:
    """General precession in longitude from *epoch_jd* to *jd_tt*, degrees.

    IAU 1976 rates (Lieske 1977) in accumulated form: with T the epoch in
    Julian centuries from J2000 and t the interval in Julian centuries,

        p_A = (5029.0966 + 2.22226 T - 0.000042 T²) t
              + (1.11113 - 0.000042 T) t² - 0.000006 t³      [arcsec]
    """
    epoch_t = (epoch_jd - 2451545.0) / 36525.0
    interval = (jd_tt - epoch_jd) / 36525.0
    seconds = (
        (5029.0966 + 2.22226 * epoch_t - 0.000042 * epoch_t * epoch_t)
        * interval
        + (1.11113 - 0.000042 * epoch_t) * interval * interval
        - 0.000006 * interval ** 3
    )
    return seconds * _ARCSEC


def _anchor_in_mean_frame(system: System) -> float:
    """The system's anchor restated for the MEAN equinox of its epoch.

    A true-frame anchor carries the nutation of its epoch date; subtracting
    it once here is what puts every system on the same footing before
    precession is applied.
    """
    if not system.anchor_is_true:
        return system.anchor
    return system.anchor - nutation(system.epoch_jd)[0]


def ayanamsa_mean(jd_ut: float, system: str = "lahiri") -> float:
    """The MEAN ayanāṁśa in degrees — the value a chart displays."""
    entry = get(system)
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    return _anchor_in_mean_frame(entry) + _accumulated_precession(
        jd_tt, entry.epoch_jd
    )


def ayanamsa_true(jd_ut: float, system: str = "lahiri") -> float:
    """The TRUE ayanāṁśa in degrees — what sidereal derivation subtracts.

    Mean plus the nutation in longitude of the date, matching the frame
    :func:`services.astro.positions.apparent_longitude` returns.
    """
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    return ayanamsa_mean(jd_ut, system) + nutation(jd_tt)[0]
