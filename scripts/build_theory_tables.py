"""Ingest VSOP87D and ELP2000-82B from CDS into coefficient modules.

The planetary and lunar theories are PUBLISHED science — Bretagnon & Francou
(1988) for VSOP87, Chapront-Touzé & Chapront (1983) for ELP2000-82B — and
their coefficient files are distributed by the CDS astronomical data centre
(catalogues VI/81 and VI/79). This script downloads those files, PROVES the
undocumented column layouts against each file's own period column, validates
landmark terms, truncates against stated error budgets, and writes
``drigganita/_vsop87d.py`` and ``drigganita/_elp2000.py`` as
committed Python data with provenance headers. The clean-room source is the theory's own distribution.

── LESSONS THE FIRST BUILD PAID FOR ────────────────────────────────────────

* The ELP files are Fortran FIXED WIDTH. ``str.split()`` glues columns the
  moment a multiplier reaches two digits with a sign — ELP10's
  `` 0  0  8-16  4  5`` — and silently drops the line, which is exactly
  where the celebrated multi-planet resonances live (the ~14″ Venus term
  among them). Everything is sliced by column now.
* The period column is a built-in CHECKSUM: a line's argument frequency,
  computed from the claimed column meanings, must reproduce the period the
  file prints. The build refuses to emit if more than 2% of lines disagree,
  so a wrong column mapping cannot produce a plausible-looking corrupt
  theory.
* The Earth-figure file (ELP4) is not negligible: it carries the ~7″
  sin(node) term. It is ingested; the families that measure tiny (tides,
  Moon figure, relativity, t² solar-eccentricity — each well under 0.02″
  total) are skipped with their sums stated.

── TRUNCATION IS A BUDGET, NOT A COUNT ─────────────────────────────────────

VSOP87 terms are dropped from the amplitude-sorted tail only while the SUM
of dropped amplitudes stays under budget (0.03 arcsec-equivalent per power
for L and B, 5e-7 au for R), so the truncation error is bounded by
construction. ELP terms keep everything at or above stated amplitude floors,
with the dropped sums printed. The final arbiter for all of it is
the Horizons acceptance suite: the assembled chain must land within its
bounds of NASA's numbers or it does not ship.

Usage (network; one-time, rerun only to regenerate):

    python scripts/build_theory_tables.py
"""

from __future__ import annotations

import ssl
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:  # certifi helps on platforms with a stale system CA bundle
    import certifi  # noqa: E402

    CTX = ssl.create_default_context(cafile=certifi.where())
except ModuleNotFoundError:  # pragma: no cover
    CTX = ssl.create_default_context()
CDS = "https://cdsarc.cds.unistra.fr/ftp"
OUT_DIR = Path(__file__).resolve().parents[1] / "drigganita"

VSOP_FILES = {
    "mercury": "VI/81/VSOP87D.mer",
    "venus": "VI/81/VSOP87D.ven",
    "earth": "VI/81/VSOP87D.ear",
    "mars": "VI/81/VSOP87D.mar",
    "jupiter": "VI/81/VSOP87D.jup",
    "saturn": "VI/81/VSOP87D.sat",
}

VSOP_ANGLE_BUDGET_RAD = 0.03 / 3600.0 * 3.141592653589793 / 180.0
VSOP_R_BUDGET_AU = 5e-7

_CACHE = Path(__file__).resolve().parent / ".cds_cache"


def _fetch(path: str) -> str:
    """Fetch a catalogue file, caching locally — CDS is a shared archive."""
    _CACHE.mkdir(exist_ok=True)
    cached = _CACHE / path.replace("/", "_")
    if cached.exists():
        return cached.read_text(encoding="latin-1")
    url = f"{CDS}/{path}"
    with urllib.request.urlopen(url, timeout=120, context=CTX) as response:
        text = response.read().decode("latin-1")
    cached.write_text(text, encoding="latin-1")
    return text


def _truncate(terms: list[tuple], amp_index: int, budget: float) -> list[tuple]:
    """Drop smallest-amplitude terms while the dropped SUM stays in budget."""
    ordered = sorted(terms, key=lambda t: -abs(t[amp_index]))
    dropped = 0.0
    kept = len(ordered)
    for i in range(len(ordered) - 1, -1, -1):
        if dropped + abs(ordered[i][amp_index]) > budget:
            break
        dropped += abs(ordered[i][amp_index])
        kept = i
    return ordered[:kept]


# ─────────────────────────────── VSOP87D ───────────────────────────────────


def build_vsop() -> str:
    lines_out = []
    total_kept = total_all = 0
    for planet, path in VSOP_FILES.items():
        text = _fetch(path)
        series: dict[str, dict[int, list[tuple[float, float, float]]]] = {
            "L": {}, "B": {}, "R": {},
        }
        var = power = None
        for line in text.splitlines():
            if "VSOP87 VERSION" in line:
                var = {"1": "L", "2": "B", "3": "R"}[
                    line.split("VARIABLE")[1].split()[0]
                ]
                power = int(line.split("*T**")[1].split()[0])
                series[var].setdefault(power, [])
                continue
            parts = line.split()
            if len(parts) < 3 or var is None:
                continue
            a, b, c = (float(x) for x in parts[-3:])
            series[var][power].append((a, b, c))

        for var, powers in series.items():
            budget = VSOP_R_BUDGET_AU if var == "R" else VSOP_ANGLE_BUDGET_RAD
            for power in sorted(powers):
                terms = powers[power]
                total_all += len(terms)
                kept = _truncate(terms, 0, budget)
                total_kept += len(kept)
                powers[power] = kept
        print(
            f"  vsop {planet:8} kept "
            + " ".join(
                f"{v}:{sum(len(t) for t in series[v].values())}"
                for v in ("L", "B", "R")
            )
        )
        lines_out.append(f'    "{planet}": {{')
        for var in ("L", "B", "R"):
            lines_out.append(f'        "{var}": {{')
            for power in sorted(series[var]):
                terms = series[var][power]
                if not terms:
                    continue  # a fully truncated power is simply absent
                rows = ", ".join(
                    f"({a!r}, {b!r}, {c!r})" for a, b, c in terms
                )
                lines_out.append(f"            {power}: ({rows},),")
            lines_out.append("        },")
        lines_out.append("    },")
    print(f"  vsop total: kept {total_kept} of {total_all} terms")

    return (
        '"""VSOP87D coefficients, generated by scripts/build_theory_tables.py.\n'
        "\n"
        "Source: Bretagnon & Francou 1988, via CDS catalogue VI/81\n"
        f"({CDS}/VI/81/), heliocentric spherical variables, mean dynamical\n"
        "ecliptic and equinox OF DATE; tau is Julian millennia TT from J2000.\n"
        "Truncated by amplitude with the dropped-sum budgets stated in the\n"
        "build script. DO NOT EDIT BY HAND - regenerate.\n"
        '"""\n\n'
        "SERIES = {\n" + "\n".join(lines_out) + "\n}\n"
    )


# ─────────────────────────────── ELP2000-82B ───────────────────────────────

# Argument rates in degrees per Julian century (TT), J2000. The Delaunay and
# lunar rates are Chapront's fits as published in Meeus ch. 47; the planetary
# mean-longitude rates are the standard VSOP-era values. Used twice: to build
# arguments at evaluation time, and here to PROVE each file's column meaning
# against its own period column.
ARG_RATES = {
    "Me": 149472.6746358, "V": 58517.8156748, "T": 35999.3728521,
    "Ma": 19140.2993313, "J": 3034.9056746, "S": 1222.1137940,
    "U": 428.4669983, "N": 218.4862002,
    "D": 445267.1114034, "lp": 35999.0502909, "l": 477198.8675055,
    "F": 483202.0175233,
    # zeta = W1 (the Moon's mean longitude) plus general precession.
    "zeta": 481267.8812342 + 5029.0966 / 3600.0,
}

ARG_ORDER = (
    "Me", "V", "T", "Ma", "J", "S", "U", "N", "zeta", "D", "lp", "l", "F",
)

#: file -> (n_int_columns, column meanings in file order, t_power)
ELP_FAMILIES = {
    "ELP1": (4, ("D", "lp", "l", "F"), 0),
    "ELP4": (5, ("zeta", "D", "lp", "l", "F"), 0),
    "ELP10": (11, ("Me", "V", "T", "Ma", "J", "S", "U", "N", "D", "l", "F"), 0),
    "ELP13": (11, ("Me", "V", "T", "Ma", "J", "S", "U", "N", "D", "l", "F"), 1),
    # Table 2 carries SEVEN planets (no Neptune) and all four Delaunay
    # arguments — decoded from the file's own period column: its largest
    # terms read T + D - F, the 18.6-year lunar node, which no
    # eight-planet mapping can produce.
    "ELP16": (11, ("Me", "V", "T", "Ma", "J", "S", "U", "D", "lp", "l", "F"), 0),
    "ELP19": (11, ("Me", "V", "T", "Ma", "J", "S", "U", "D", "lp", "l", "F"), 1),
}

#: keep-amplitude floors, arcsec (t-families: arcsec per Julian century).
ELP_FLOOR = {"ELP1": 0.0005, "ELP4": 0.0005, "ELP10": 0.001,
             "ELP13": 0.001, "ELP16": 0.0005, "ELP19": 0.001}


def _parse_fixed(line: str, n_ints: int):
    """n_ints I3 fields, then the floats (phase, amplitude, period)."""
    ints = []
    for i in range(n_ints):
        field = line[i * 3:(i + 1) * 3]
        if not field.strip():
            return None
        try:
            ints.append(int(field))
        except ValueError:
            return None
    rest = line[n_ints * 3:].split()
    if not rest:
        return None
    if n_ints == 4:  # ELP1 main problem: amplitude then six partials
        return ints, None, float(rest[0]), None
    if len(rest) < 3:
        return None
    return ints, float(rest[0]), float(rest[1]), float(rest[2])


def _check_periods(name: str, cols, rows) -> None:
    """Every line's argument frequency must reproduce its period column."""
    checked = mismatched = 0
    for ints, _phase, amp, period in rows:
        if period is None or abs(amp) < 0.001 or abs(period) < 1e-9:
            continue
        freq = sum(k * ARG_RATES[c] for k, c in zip(ints, cols))
        if abs(freq) < 1e-9:
            continue
        implied_years = abs(360.0 / freq) * 100.0
        checked += 1
        # 2% relative, plus half a unit of the file's printed precision —
        # periods are printed to 0.01 y, so a 7-day term can differ from its
        # exact value by a legitimate 2.6% before anything is wrong.
        if abs(implied_years - abs(period)) > 0.02 * abs(period) + 0.006:
            mismatched += 1
    assert checked > 0 and mismatched / checked < 0.02, (
        f"{name}: {mismatched}/{checked} period mismatches — the column "
        f"mapping {cols} is wrong; refusing to emit a corrupt theory"
    )
    print(f"  {name}: period checksum {checked - mismatched}/{checked} OK")


def build_elp() -> str:
    families = {}
    for name, (n_ints, cols, t_power) in ELP_FAMILIES.items():
        text = _fetch(f"VI/79/{name}")
        rows = []
        for line in text.splitlines()[1:]:
            parsed = _parse_fixed(line, n_ints)
            if parsed:
                rows.append(parsed)
        if name != "ELP1":
            _check_periods(name, cols, rows)
        floor = ELP_FLOOR[name]
        kept = [r for r in rows if abs(r[2]) >= floor]
        dropped = sum(abs(r[2]) for r in rows) - sum(abs(r[2]) for r in kept)
        biggest = max(rows, key=lambda r: abs(r[2]))
        print(f"  {name}: {len(rows)} terms, kept {len(kept)} "
              f"(floor {floor}, dropped-sum {dropped:.3f} as), "
              f"largest {biggest[2]:+.3f} at {biggest[0]}")
        families[name] = (cols, t_power, kept)

    # landmark terms: the theory's own famous features, or the parse is wrong
    main = {tuple(i): a for i, _p, a, _t in families["ELP1"][2]}
    for key, expect in {
        (0, 0, 1, 0): 22639.55, (2, 0, -1, 0): 4586.43,
        (2, 0, 0, 0): 2369.91, (0, 0, 0, 2): -411.60,
    }.items():
        assert abs(main[key] - expect) < 1.5, (key, main.get(key), expect)
    assert max(abs(a) for _i, _p, a, _t in families["ELP4"][2]) > 6.0, (
        "ELP4 lost the ~7 arcsec Earth-figure term")
    assert max(abs(a) for _i, _p, a, _t in families["ELP10"][2]) > 13.0, (
        "ELP10 lost the ~14 arcsec Venus resonance")
    print("  landmarks OK (22639.55 elliptic, 7as Earth figure, 14as Venus)")

    # skipped families, with their measured total weight stated
    skipped = []
    for name, n_ints in (("ELP7", 5), ("ELP22", 5), ("ELP25", 5),
                         ("ELP28", 5), ("ELP31", 5)):
        text = _fetch(f"VI/79/{name}")
        total = sum(
            abs(p[2]) for p in
            (_parse_fixed(line, n_ints) for line in text.splitlines()[1:])
            if p
        )
        skipped.append(f"{name}: {total:.4f}")
        print(f"  {name}: total {total:.4f} as (skipped)")

    out = [
        '"""ELP2000-82B longitude series, generated by',
        "scripts/build_theory_tables.py.",
        "",
        "Source: Chapront-Touze & Chapront, CDS catalogue VI/79",
        f"({CDS}/VI/79/). Geocentric lunar longitude, mean ecliptic and",
        "equinox of date; amplitudes arcsec (t-families: arcsec per Julian",
        "century). Column meanings were VERIFIED against each file's own",
        "period column at build time. Families skipped, with measured total",
        "amplitude in arcsec: " + "; ".join(skipped),
        "DO NOT EDIT BY HAND - regenerate.",
        '"""',
        "",
        f"ARG_ORDER = {ARG_ORDER!r}",
        "",
        "# (D, lp, l, F, amplitude) - pure sine series",
    ]
    rows = ", ".join(
        f"({i[0]}, {i[1]}, {i[2]}, {i[3]}, {a!r})"
        for i, _p, a, _t in sorted(
            families["ELP1"][2], key=lambda r: -abs(r[2])
        )
    )
    out.append(f"MAIN_LONGITUDE = ({rows},)")
    out.append("")
    out.append("# (k-vector over ARG_ORDER, phase_deg, amplitude, t_power)")
    pert_rows = []
    for name, (cols, t_power, kept) in families.items():
        if name == "ELP1":
            continue
        for ints, phase, amp, _period in kept:
            kvec = [0] * len(ARG_ORDER)
            for k, c in zip(ints, cols):
                kvec[ARG_ORDER.index(c)] = k
            pert_rows.append((tuple(kvec), phase, amp, t_power))
    pert_rows.sort(key=lambda r: -abs(r[2]))
    rows = ", ".join(
        f"({tuple(k)!r}, {p!r}, {a!r}, {tp})" for k, p, a, tp in pert_rows
    )
    out.append(f"PERTURBATIONS = ({rows},)")
    return "\n".join(out) + "\n"


def main() -> None:
    vsop = build_vsop()
    (OUT_DIR / "_vsop87d.py").write_text(vsop, encoding="utf-8")
    print(f"wrote _vsop87d.py ({len(vsop)//1024} KB)")
    elp = build_elp()
    (OUT_DIR / "_elp2000.py").write_text(elp, encoding="utf-8")
    print(f"wrote _elp2000.py ({len(elp)//1024} KB)")


if __name__ == "__main__":
    main()
