"""The library against NASA — offline, from the committed reference corpus.

``tests/data/horizons_corpus.json`` holds apparent geocentric ecliptic
longitudes fetched from JPL Horizons (the query parameters are recorded in
the file itself), for 336 instants spanning 1927-2024, seven bodies plus the
mean node from its defining polynomial. This suite is the library's
acceptance test and needs no network and no other ephemeris.

── WHERE THE BOUNDS COME FROM ──────────────────────────────────────────────

Measured, then given headroom — never chosen. Max |error| vs Horizons at
first assembly (arcsec), with Swiss Ephemeris in Moshier mode against the
same corpus for scale:

    body        drigganita   swiss-moshier
    sun            0.166         0.196
    moon           1.141         2.345
    mercury        0.413         0.203
    venus          0.201         0.328
    mars           0.333         1.153
    jupiter        0.832         0.575
    saturn         0.414         0.624
    mean_node      0.018         0.085

Structural mistakes land far outside every bound: the true-vs-mean frame
confusion is ~17 arcsec, a dropped aberration ~20, an epoch scramble
degrees.
"""

import json
from pathlib import Path

import pytest

from drigganita import apparent_longitude, apparent_longitude_and_speed

CORPUS_PATH = Path(__file__).parent / "data" / "horizons_corpus.json"

#: arcseconds; see the module docstring.
BOUNDS = {
    "sun": 0.3,
    "moon": 2.0,
    "mercury": 0.5,
    "venus": 0.4,
    "mars": 0.6,
    "jupiter": 1.2,
    "saturn": 0.7,
    "mean_node": 0.1,
}


@pytest.fixture(scope="module")
def corpus():
    return json.loads(CORPUS_PATH.read_text(encoding="utf-8"))


def test_the_corpus_says_where_it_came_from(corpus):
    # Provenance is load-bearing: a reference corpus that cannot restate
    # its own query parameters cannot be regenerated or audited.
    assert corpus["schema_version"] == 1
    assert "quantity 31" in corpus["source"]
    assert "true equinox" in corpus["frame"]
    assert set(corpus["longitudes"]) == set(BOUNDS)
    for name, values in corpus["longitudes"].items():
        assert len(values) == 336, name


@pytest.mark.parametrize("body", sorted(BOUNDS))
def test_within_measured_bounds_of_nasa(corpus, body):
    bound = BOUNDS[body]
    worst = 0.0
    worst_at = None
    for jd_text, reference in corpus["longitudes"][body].items():
        ours = apparent_longitude(float(jd_text), body)
        delta = abs((ours - reference + 180.0) % 360.0 - 180.0) * 3600.0
        if delta > worst:
            worst, worst_at = delta, jd_text
    assert worst <= bound, (
        f"{body}: {worst:.3f} arcsec from the reference at JD {worst_at} "
        f"(bound {bound})"
    )


def test_speeds_have_no_station_ambiguity(corpus):
    # The retrograde flag is the speed's SIGN. The smallest |speed| sampled
    # across the corpus must clear the differencing error (~1e-5 deg/day)
    # by orders of magnitude, or a station could flip on noise.
    smallest = 1e9
    for jd_text in list(corpus["longitudes"]["sun"])[::16]:
        for body in BOUNDS:
            _lon, speed = apparent_longitude_and_speed(float(jd_text), body)
            smallest = min(smallest, abs(speed))
    assert smallest > 1e-3


def test_an_unknown_body_is_refused(corpus):
    with pytest.raises(ValueError, match="unknown body"):
        apparent_longitude(2451545.0, "pluto")
