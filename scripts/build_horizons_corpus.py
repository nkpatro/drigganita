"""Regenerate the reference corpus from JPL Horizons.

Fetches apparent geocentric ecliptic longitudes for the corpus's instants
from NASA's Horizons service and rewrites ``tests/data/horizons_corpus.json``.
One-time / regeneration-only: the committed corpus is what the acceptance
suite runs against, offline.

── THE FRAME, SETTLED EMPIRICALLY BEFORE THE FIRST FETCH ───────────────────

Horizons quantity 31 (ObsEcLon) is the apparent longitude referred to the
ecliptic and TRUE equinox of date — the same frame ``apparent_longitude``
returns. Probed before fetching at scale: at JD 2448057.71 the Sun matched
a true-of-date computation to 0.087 arcsec while a mean-of-date one missed
by 12.751 (the nutation). Get the frame wrong and the corpus is confidently
wrong by ~17 arcsec everywhere.

── ROWS ARE MATCHED BY TIMESTAMP, NOT POSITION ─────────────────────────────

Horizons returns rows in CHRONOLOGICAL order regardless of the order epochs
were requested in. The first build paired rows by position and produced
deltas of up to 180 degrees; rows are now matched by their echoed timestamp
and an unmatched row is fatal rather than guessed.

── RAHU ────────────────────────────────────────────────────────────────────

The mean lunar node is a CONVENTION, not a body Horizons serves. Its
reference values come from the standard polynomial (Meeus ch. 47, mean
equinox of date) folded to true of date with this library's own nutation.
Ketu is Rahu + 180 by definition and is never stored.

Usage (network):

    python scripts/build_horizons_corpus.py
"""

from __future__ import annotations

import json
import ssl
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from drigganita.deltat import delta_t_seconds  # noqa: E402
from drigganita.julian_day import julian_day_ymd  # noqa: E402
from drigganita.nutation import nutation  # noqa: E402

try:
    import certifi

    CTX = ssl.create_default_context(cafile=certifi.where())
except ModuleNotFoundError:  # pragma: no cover
    CTX = ssl.create_default_context()

CORPUS_PATH = (
    Path(__file__).resolve().parents[1] / "tests" / "data" / "horizons_corpus.json"
)

API = "https://ssd.jpl.nasa.gov/api/horizons.api"

#: Planet CENTRES, not system barycentres — the difference is
#: milliarcseconds at these distances, but there is no reason to carry it.
TARGETS = {
    "sun": "10",
    "moon": "301",
    "mercury": "199",
    "venus": "299",
    "mars": "499",
    "jupiter": "599",
    "saturn": "699",
}

#: The exact query per body (COMMAND and TLIST filled in), recorded in the
#: corpus verbatim — a corpus that cannot restate its own provenance cannot
#: be audited.
QUERY = {
    "format": "json",
    "OBJ_DATA": "'NO'",
    "MAKE_EPHEM": "'YES'",
    "EPHEM_TYPE": "'OBSERVER'",
    "CENTER": "'500@399'",       # geocentric
    "QUANTITIES": "'31'",        # ObsEcLon/ObsEcLat, true equinox of date
    "TLIST_TYPE": "'JD'",        # epochs are JD UT
    "CSV_FORMAT": "'YES'",
    "ANG_FORMAT": "'DEG'",
    "EXTRA_PREC": "'YES'",
}

#: Epochs per GET request: keeps each URL near 1 KB, safely inside every
#: intermediary's silent truncation threshold.
CHUNK = 60


def _fetch_chunk(command: str, jds: list[float]) -> dict[float, float]:
    params = dict(QUERY)
    params["COMMAND"] = f"'{command}'"
    params["TLIST"] = "'" + " ".join(f"{jd:.10f}" for jd in jds) + "'"
    url = API + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=120, context=CTX) as response:
        payload = json.loads(response.read().decode())
    text = payload["result"]
    if "$$SOE" not in text:
        raise RuntimeError(f"Horizons returned no ephemeris: {text[:400]}")
    rows = [
        line
        for line in text[text.index("$$SOE"): text.index("$$EOE")].splitlines()
        if line.strip() and "$$SOE" not in line
    ]
    if len(rows) != len(jds):
        raise RuntimeError(f"asked for {len(jds)} epochs, got {len(rows)} rows")
    out: dict[float, float] = {}
    for row in rows:
        cols = [c.strip() for c in row.split(",")]
        stamp = datetime.strptime(cols[0], "%Y-%b-%d %H:%M:%S.%f")
        row_jd = julian_day_ymd(
            stamp.year,
            stamp.month,
            stamp.day,
            stamp.hour + stamp.minute / 60 + stamp.second / 3600
            + stamp.microsecond / 3.6e9,
        )
        jd = min(jds, key=lambda j: abs(j - row_jd))
        if abs(jd - row_jd) > 1e-5:  # 0.86 s; the echo is printed to the ms
            raise RuntimeError(f"row {cols[0]} matches no requested epoch")
        # CSV columns: date, [flags...], ObsEcLon, ObsEcLat, trailing empty
        out[jd] = float(cols[-3])
    if len(out) != len(jds):
        raise RuntimeError("timestamp matching collapsed two epochs into one")
    return out


def _mean_node_true_of_date(jd_ut: float) -> float:
    """Rahu from the defining polynomial, folded to true of date."""
    jd_tt = jd_ut + delta_t_seconds(jd_ut) / 86400.0
    t = (jd_tt - 2451545.0) / 36525.0
    omega = (
        125.0445479
        - 1934.1362891 * t
        + 0.0020754 * t * t
        + t ** 3 / 467441.0
        - t ** 4 / 60616000.0
    )
    return (omega + nutation(jd_tt)[0]) % 360.0


def main() -> None:
    existing = json.loads(CORPUS_PATH.read_text(encoding="utf-8"))
    jds = sorted(float(j) for j in existing["longitudes"]["sun"])
    print(f"regenerating for the corpus's own {len(jds)} instants")

    longitudes: dict[str, dict[str, float]] = {}
    for body, command in TARGETS.items():
        merged: dict[float, float] = {}
        for i in range(0, len(jds), CHUNK):
            merged.update(_fetch_chunk(command, jds[i:i + CHUNK]))
            print(f"  {body:8} {len(merged):3}/{len(jds)}")
            time.sleep(1.0)  # a public service; be polite
        longitudes[body] = {f"{jd:.10f}": lon for jd, lon in merged.items()}

    longitudes["mean_node"] = {
        f"{jd:.10f}": _mean_node_true_of_date(jd) for jd in jds
    }
    print("  mean_node from the defining polynomial (not a Horizons body)")

    CORPUS_PATH.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "source": "JPL Horizons API (ssd.jpl.nasa.gov), quantity 31",
                "frame": (
                    "geocentric apparent ecliptic longitude, true equinox of "
                    "date, UT epochs; probe: Sun @2448057.71 matched a "
                    "true-of-date computation to 0.087 arcsec, mean-of-date "
                    "missed by 12.751 arcsec"
                ),
                "query": {k: v for k, v in QUERY.items() if k != "format"},
                "targets": TARGETS,
                "mean_node": (
                    "Meeus ch.47 mean-node polynomial (TT) + nutation in "
                    "longitude, both from this library"
                ),
                "longitudes": longitudes,
            },
            indent=1,
        ),
        encoding="utf-8",
    )
    print(f"wrote {CORPUS_PATH}")


if __name__ == "__main__":
    main()
