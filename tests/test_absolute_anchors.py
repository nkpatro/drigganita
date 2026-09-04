"""Anchors from the published theories themselves.

No reference implementation appears anywhere in this file: every assertion
is a value the theory states (J2000, the Julian-Day noon convention, a
worked example from Meeus, the Lahiri epoch constant, the precession rate)
or a structural property that must hold on geometric grounds alone — the
ascendant genuinely rising being the one that has already caught a real
regression, when an early draft returned the setting point.
"""

import math
from datetime import datetime

import pytest

from drigganita import (
    ayanamsa_mean,
    ayanamsa_true,
    delta_t_seconds,
    julian_day,
    lahiri_mean,
    lahiri_true,
    mean_obliquity,
    nutation,
    tropical_ascendant,
)

#: Worldwide: both hemispheres, east and west of Greenwich, equator to 64 N.
PLACES = [
    (16.5, 80.6),      # Vijayawada
    (28.6, 77.2),      # Delhi
    (-33.87, 151.2),   # Sydney
    (43.65, -79.38),   # Toronto
    (51.5, -0.12),     # London
    (-1.29, 36.82),    # Nairobi
    (35.68, 139.69),   # Tokyo
    (37.77, -122.42),  # San Francisco
    (-34.6, -58.4),    # Buenos Aires
    (64.1, -21.9),     # Reykjavik
]


class TestJulianDay:
    def test_j2000_is_jd_2451545(self):
        assert julian_day(datetime(2000, 1, 1, 12)) == 2451545.0

    def test_a_julian_day_begins_at_noon(self):
        # The classic half-day mistake, pinned from both sides of it.
        assert julian_day(datetime(2000, 1, 1, 0)) == 2451544.5
        assert julian_day(datetime(1999, 12, 31, 12)) == 2451544.0

    def test_meeus_worked_example_7a(self):
        # Sputnik's launch epoch, the book's own check value.
        assert julian_day(datetime(1957, 10, 4, 19, 26, 24)) == pytest.approx(
            2436116.31, abs=1e-6
        )


class TestObliquityAndNutation:
    def test_obliquity_is_near_23_degrees_26_minutes(self):
        # Meeus example 22.a: epsilon-zero for 1987-04-10 is 23.44095 deg.
        # Coarse on purpose: catches unit slips, not model refinements.
        jd_tt = julian_day(datetime(1987, 4, 10)) + 55.0 / 86400.0
        assert mean_obliquity(jd_tt) == pytest.approx(23.44095, abs=1e-4)

    def test_nutation_magnitude_is_sane(self):
        # dpsi stays within +/-19 arcsec, deps within +/-10, and both move:
        # a sign error in a large term escapes these bands.
        seen = []
        for month in range(1, 13):
            dpsi, deps = nutation(julian_day(datetime(2005, month, 15)))
            assert abs(dpsi) < 19.0 / 3600.0
            assert abs(deps) < 10.0 / 3600.0
            seen.append(dpsi)
        assert max(seen) != min(seen)


class TestDeltaT:
    def test_delta_t_is_seconds_not_days(self):
        # ~69 s in the modern era; a unit slip is off by 86400x.
        assert 60.0 < delta_t_seconds(julian_day(datetime(2020, 6, 1))) < 80.0

    def test_the_measured_era_is_flat_recently(self):
        # Measured delta-T flattened near 69 s after 2016; the polynomial
        # fits keep climbing. This pins that the table, not the fit, answers.
        assert abs(
            delta_t_seconds(julian_day(datetime(2023, 1, 1))) - 69.2
        ) < 1.0


class TestLahiri:
    def test_the_anchor_is_the_published_constant(self):
        # The definition itself: 23 deg 15' 00.658" at the Calendar Reform
        # Committee epoch (1956 March 21.0), TRUE equinox of that date.
        anchor = 23.0 + 15.0 / 60.0 + 0.658 / 3600.0
        assert lahiri_true(2435553.5) == pytest.approx(
            anchor, abs=0.01 / 3600.0
        )

    def test_it_grows_at_the_precession_rate(self):
        # ~50.29 arcsec/year: the ayanamsa IS accumulated precession.
        decade = (
            lahiri_mean(2451545.0 + 3652.5) - lahiri_mean(2451545.0 - 3652.5)
        ) * 3600.0 / 20.0
        assert decade == pytest.approx(50.29, abs=0.05)

    def test_true_and_mean_differ_by_nutation(self):
        # Two values 17 arcsec apart; collapsing them moves every chart by
        # the same amount, uniformly and plausibly.
        for month in (1, 4, 7, 10):
            jd = julian_day(datetime(2010, month, 15))
            gap = abs(lahiri_true(jd) - lahiri_mean(jd)) * 3600.0
            assert 0.1 < gap < 20.0


class TestRaman:
    """Raman's own published constant, and the registry around it."""

    def test_the_anchor_is_the_published_constant(self):
        # B. V. Raman's 21 deg 00' 50" at 1900 January 1.0 — stated for the
        # MEAN equinox, unlike Lahiri's true-frame CRC anchor. Reading it in
        # the wrong frame costs that date's nutation, ~18 arcsec.
        assert ayanamsa_mean(2415020.5, "raman") == pytest.approx(
            21.0 + 50.0 / 3600.0, abs=0.01 / 3600.0
        )

    def test_it_is_about_1_4_degrees_below_lahiri(self):
        # A published relationship, and era-invariant because the two share
        # a precession model: Raman runs ~1.446 deg behind Lahiri.
        for jd in (2432596.65, 2448057.71, 2460569.00):
            gap = ayanamsa_mean(jd, "lahiri") - ayanamsa_mean(jd, "raman")
            assert gap == pytest.approx(1.4463, abs=0.002)

    def test_it_is_anchored_at_1900_not_at_a_zero_year(self):
        # The popular "Raman is zero in 397 CE" restatement, accumulated
        # through the same precession model, misses the real system by
        # ~350 arcsec. Pinning the declared epoch is what stops a later
        # "simplification" to the rounded version: a zero-year anchor would
        # sit near JD 1867000, not 1900's 2415020.5.
        from drigganita.ayanamsa import get

        entry = get("raman")
        assert entry.epoch_jd == 2415020.5
        assert entry.anchor_is_true is False  # stated for the MEAN equinox

    def test_true_and_mean_differ_by_nutation(self):
        for jd in (2432596.65, 2448057.71):
            gap = abs(
                ayanamsa_true(jd, "raman") - ayanamsa_mean(jd, "raman")
            ) * 3600.0
            assert 0.1 < gap < 20.0


class TestTheRegistry:
    def test_lahiri_is_the_default_system(self):
        from drigganita import lahiri_true

        assert ayanamsa_true(2448057.71) == lahiri_true(2448057.71)

    def test_registered_systems_are_listed(self):
        from drigganita import systems

        assert "lahiri" in systems() and "raman" in systems()

    def test_every_system_records_where_its_constant_came_from(self):
        # A constant nobody can trace is a constant nobody can audit.
        from drigganita import SYSTEMS

        for entry in SYSTEMS:
            assert len(entry.source) > 40, entry.key
            assert entry.name and entry.epoch_jd > 2000000.0

    def test_an_unknown_system_names_what_exists(self):
        # NOT "krishnamurti": that was the example until it was registered,
        # at which point this test would have kept passing while asserting
        # nothing at all. A key nobody plans to ship keeps it honest.
        with pytest.raises(KeyError, match="lahiri"):
            ayanamsa_true(2448057.71, "no_such_tradition")


class TestAscendant:
    def test_the_ascendant_genuinely_rises(self):
        # A rising point sits roughly a quarter turn EAST of the meridian:
        # hour angle (RAMC - RA) near -90 deg. The SETTING point — which an
        # early draft returned — lands near +90, so a generous band around
        # -90 separates the two with no reference implementation at all.
        from drigganita.ascendant import apparent_sidereal_time
        from drigganita.nutation import true_obliquity

        jd = julian_day(datetime(1990, 6, 15, 5))
        eps = math.radians(true_obliquity(jd + delta_t_seconds(jd) / 86400.0))
        for lat, lon in PLACES:
            if abs(lat) > 60:
                continue  # geometric amplification blurs "a quarter turn"
            asc = tropical_ascendant(jd, lat, lon)
            lam = math.radians(asc)
            ra = math.degrees(
                math.atan2(math.sin(lam) * math.cos(eps), math.cos(lam))
            )
            ramc = (apparent_sidereal_time(jd) + lon) % 360.0
            hour_angle = (ramc - ra + 540.0) % 360.0 - 180.0
            assert -150.0 < hour_angle < -30.0, (lat, lon, asc, hour_angle)

    def test_the_polar_case_still_rises(self):
        # Above the polar circles the ecliptic-horizon geometry can invert
        # and the bare arctangent returns the setting point; the rising
        # selector must correct it. Tromso is the latitude that caught this.
        from drigganita.ascendant import apparent_sidereal_time
        from drigganita.nutation import true_obliquity

        for hour in range(0, 24, 3):
            jd = julian_day(datetime(1988, 3, 21, hour))
            eps = math.radians(
                true_obliquity(jd + delta_t_seconds(jd) / 86400.0)
            )
            asc = tropical_ascendant(jd, 69.649, 18.955)
            lam = math.radians(asc)
            ra = math.degrees(
                math.atan2(math.sin(lam) * math.cos(eps), math.cos(lam))
            )
            ramc = (apparent_sidereal_time(jd) + 18.955) % 360.0
            hour_angle = (ramc - ra + 540.0) % 360.0 - 180.0
            assert -180.0 < hour_angle < 0.0, (hour, asc, hour_angle)
