"""Optional comparative suite: this library differenced against Swiss
Ephemeris.

Skips in its entirety unless ``pyswisseph`` happens to be installed — it is
not a dependency, and the Horizons corpus remains the authoritative net
either way. Where both are present, the two implementations describe the
same published definitions, so their disagreement should stay small and
smooth; the bounds below are roughly twice the measured worst cases.
"""

import json
import random
from datetime import datetime, timedelta
from pathlib import Path

import pytest

swe = pytest.importorskip("swisseph")

from drigganita import (  # noqa: E402
    ayanamsa_mean,
    ayanamsa_true,
    julian_day,
    lahiri_mean,
    lahiri_true,
    mean_obliquity,
    nutation,
    tropical_ascendant,
)

CORPUS_PATH = Path(__file__).parent / "data" / "horizons_corpus.json"

PLACES = [
    (16.5, 80.6), (28.6, 77.2), (-33.87, 151.2), (43.65, -79.38),
    (51.5, -0.12), (-1.29, 36.82), (35.68, 139.69), (37.77, -122.42),
    (-34.6, -58.4), (64.1, -21.9),
]


@pytest.fixture(scope="module")
def corpus_jds():
    corpus = json.loads(CORPUS_PATH.read_text(encoding="utf-8"))
    return sorted(float(j) for j in corpus["longitudes"]["sun"])


def test_julian_day_is_bit_exact():
    rng = random.Random(112)
    base = datetime(1900, 1, 1)
    for _ in range(500):
        moment = base + timedelta(
            days=rng.uniform(0, 73000), seconds=rng.uniform(0, 86400)
        )
        hours = (
            moment.hour + moment.minute / 60 + moment.second / 3600
            + moment.microsecond / 3.6e9
        )
        assert julian_day(moment) == swe.julday(
            moment.year, moment.month, moment.day, hours
        )


def test_nutation_and_obliquity_within_bounds(corpus_jds):
    for jd in corpus_jds[::7]:
        jd_tt = jd + swe.deltat(jd)
        dpsi, deps = nutation(jd_tt)
        values, _ = swe.calc_ut(jd, swe.ECL_NUT, swe.FLG_MOSEPH)
        assert abs(dpsi - values[2]) * 3600 < 0.05
        assert abs(deps - values[3]) * 3600 < 0.05
        assert abs(mean_obliquity(jd_tt) - values[1]) * 3600 < 0.1


def test_lahiri_within_bounds(corpus_jds):
    # Worst measured 0.21 arcsec over 1948-2030 — a smooth drift that is
    # IAU 1976 vs Vondrak precession, two readings of one definition.
    swe.set_sid_mode(swe.SIDM_LAHIRI, 0, 0)
    for jd in corpus_jds[::5]:
        _, swiss_true = swe.get_ayanamsa_ex_ut(jd, swe.FLG_MOSEPH)
        assert abs(lahiri_true(jd) - swiss_true) * 3600 < 0.5
        assert abs(lahiri_mean(jd) - swe.get_ayanamsa_ut(jd)) * 3600 < 0.5


def test_raman_within_bounds(corpus_jds):
    # Derived from Raman's own published 1900 constant, never calibrated
    # against this library — measured worst 1.1 arcsec, bounded at 2.
    swe.set_sid_mode(swe.SIDM_RAMAN, 0, 0)
    for jd in corpus_jds[::5]:
        _, swiss_true = swe.get_ayanamsa_ex_ut(jd, swe.FLG_MOSEPH)
        assert abs(ayanamsa_true(jd, "raman") - swiss_true) * 3600 < 2.0
        assert abs(ayanamsa_mean(jd, "raman") - swe.get_ayanamsa_ut(jd)) * 3600 < 2.0


def test_ascendant_within_bounds(corpus_jds):
    # Worst measured 1.907 arcsec across 3360 cases; a wrong rising point
    # misses by 180 degrees, a frame slip by ~17 arcsec.
    for jd in corpus_jds[::7]:
        for lat, lon in PLACES:
            _cusps, ascmc = swe.houses_ex(jd, lat, lon, b"W", 0)
            ours = tropical_ascendant(jd, lat, lon)
            delta = abs((ours - ascmc[0] + 180.0) % 360.0 - 180.0) * 3600.0
            assert delta < 4.0, (jd, lat, lon, delta)
