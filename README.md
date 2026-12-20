# TRISHELL — LEO PNT constellation mission-planning study

Design, simulation and trade-off study for a commercial **LEO Positioning, Navigation & Timing** constellation
(problem statement: [`docs/reference/problem_statement.pdf`](docs/reference/problem_statement.pdf)).
Everything is implemented **twice** — MATLAB (primary, toolbox-free) and Python (numpy/scipy/matplotlib) — and
the two implementations are cross-validated against each other.

**Report:** [`docs/report/report.pdf`](docs/report/report.pdf) (LaTeX source alongside) ·
**Review of the original code:** [`docs/OLD_SIM_REVIEW.md`](docs/OLD_SIM_REVIEW.md)

## The proposed architecture — TRISHELL (222 operational + 28 spares = 250)

| Shell | Planes × sats | Altitude | Inclination | Role |
|---|---|---|---|---|
| SSO | 3 × 18 = 54 | 1430 km | 101.6° (sun-sync, LTAN 06/10/14 h) | polar caps + India day-parts |
| MID | 8 × 16 = 128 | 1400 km | 55° (Walker F=3) | 55°N…20°S band |
| LOW | 4 × 10 = 40 | 1370 km | 25° (Walker F=1) | India / equatorial density |

Shells are stacked 30 km apart (no shared orbit radius → no inter-shell conjunctions by design); Walker phasing was
chosen by pair-wise close-approach scan (F=0/2 in the LOW shell produce **0 km** separation).

| Result (24 h, area-weighted) | 10° mask | 15° mask |
|---|---|---|
| ≥4 satellites, core band 20°S–55°N | 100 % (min 6) | 100 % (min 4) |
| Mean visible satellites (core / India) | 11.4 / 11.5 | 8.6 / 8.6 |
| Availability (N≥4 & PDOP≤6), core | 99.9 % | 98.2 % |
| ≥4 satellites, 70°S–70°N | 100 % | 99.96 % |
| Max Doppler (L1) / rate | 30.7 kHz / 159 Hz/s | 30.2 kHz / 159 Hz/s |

Head-to-head (15° mask, core availability / sats): **TRISHELL 98.2 % / 222**, Vyomic 244-sat (10×10 @38° + 12×12 @65°, 1250 km)
97.5 % / 244 — equal at 10°, but weaker towards the poles (93.9 % globally, zero satellites in view in places) and 0.40 vs 0.44 %/sat —,
Xona 258 87.7 % / 258. Vyomic's inclinations are as given (their phasing is assumed, F=1); Xona's per-plane split is an **assumption**.

Figures follow the original dark dashboard style (01 constellation + tracking stations, 02 FoM maps, 03 statistical bounds, 04 trade dashboard,
05 ISL spanning tree + hop grid, 06 phasing, 07 resilience, 08/09 comparison, 10 single-beam GS schedule, 11-13 architecture comparison maps / rejected alternatives / DOP+accuracy, 14 ISL topologies across constellations, 15 launch phasing); arrows mark ↑ higher / ↓ lower is better.

Also covered: phased launch plan (India MVP → regional → global → spares), spares/failure Monte-Carlo, disposal ΔV with an
orbit-averaged drag integrator, collision-avoidance strategy, RF-ISL study (3 fixed + 1 temporary link, one ground station),
altitude trade 1000–1500 km, seasonal (RAAN-drift) robustness.

## Web viewer (GitHub Pages)

[`web/`](web) is a static, dependency-free browser version of the explorer: 3D globe with live orbits, skyplot, DOP / Doppler telemetry,
global satellites-in-view map and a 24 h availability strip, for TRISHELL, Vyomic-244, Xona-258, GPS (24 nominal) and NavIC/IRNSS (7). The engine
([`web/js/core.js`](web/js/core.js)) is a JavaScript port of `python/vpnt` and matches it to ~1e-11 (`python3 web/tests/parity.py`).
Run locally: `cd web && python3 -m http.server` → http://localhost:8000. Deep links: `?c=Xona%20258&lat=51.5&lon=-0.12&mask=15&t=20000&play=1`.
Deployed by [`.github/workflows/pages.yml`](.github/workflows/pages.yml) (repo *Settings → Pages → Source: GitHub Actions*).

## Design / current / planned — one variant per system

Every real system exists in up to three versions: **design** (idealised nominal slots), **current** (real in-orbit satellites from a CelesTrak TLE snapshot, [`data/tle`](data/tle), regenerate with
`python python/scripts/import_tle.py --fetch`) and **planned / future** (announced expansions, illustrative slot layouts; TRISHELL has its staged deployment phases 1–4). They overlap, so only **one
variant per system** can be selected (web) or combined (`+` in Python/MATLAB); the disagreements between them are listed in
[`docs/results/DISCREPANCIES.md`](docs/results/DISCREPANCIES.md) (e.g. NavIC's real slots differ from the nominal design, QZSS-6 already belongs to the planned 7-satellite layout).
Eccentric orbits (QZSS QZO, two Galileo launch-anomaly satellites) are modelled properly in all three engines.

## All constellations compared

Every built-in system — TRISHELL, Vyomic 244, Xona 258, GPS, Galileo, GLONASS, BeiDou-3, NavIC, QZSS, Iridium — is evaluated and written to its own folder
under [`docs/results/constellations/`](docs/results/constellations) (definition as a ready-to-edit config JSON, metrics, latitude profile, coverage maps).
The comparative study with tables and figure is [`docs/results/COMPARISON.md`](docs/results/COMPARISON.md); regenerate with `python python/scripts/study_all.py`.
In the web viewer, pick any combination of systems (they are evaluated together as one ideal receiver); in Python/MATLAB join names with `+` (`gps+galileo+beidou`).

## Run any constellation from a config file

One JSON file describes a constellation (Walker shells and/or explicit satellites; format and template in
[`web/constellations/`](web/constellations/README.md)). The same file works in all three tools:

```bash
python python/scripts/run_config.py my.json              # Python: coverage / DOP / availability table + CSV
matlab -batch "run_config('my.json')"                    # MATLAB (run_config('folder') for several)
# web viewer: drop my.json onto the page,
```
TRISHELL, Vyomic 244, Xona 258, GPS (24 nominal) and NavIC/IRNSS (7) stay built in (native definitions in all three tools); config files are for adding others. The tests check that a config describing a built-in reproduces it exactly.

## Quick start

**MATLAB** (R2024b+, no toolboxes — uses base `graph`, `pageinv`):
```matlab
cd matlab
run_demo                       % tests + full FoM report + saves dashboard figures (matlab/figures) + interactive explorer
run_demo('gui',false)          % same without the explorer
run_demo('figures',false)      % skip figure export
run_demo('compare',true)       % + TRISHELL vs Vyomic-244 vs Xona-258 head-to-head
run_all                        % complete study, regenerates every figure in docs/figures (~15 min)
compare_architectures          % full architecture comparison incl. Vyomic inclination sweep
isl_comparison                 % 4 ISL topologies x 4 constellations (docs/results/isl_comparison.csv, fig 14)
```
**Python** (3.9+):
```bash
pip install -r python/requirements.txt
cd python
python run_demo.py             # tests + quick metrics (~1 min)
python run_demo.py --gui       # ... then the interactive explorer
python run_demo.py --full --compare
python -m unittest discover -s tests -v
```

## Repository layout
```
matlab/            primary implementation  (src/ library, tests/, run_demo.m, run_all.m, compare_architectures.m, isl_comparison.m)
python/            same engine in Python   (vpnt/ package, scripts/, tests/, results/ reference JSON, run_demo.py)
docs/report/       LaTeX report (+ compiled PDF)      docs/figures/  plots      docs/results/  CSV tables
docs/OLD_SIM_REVIEW.md   audit of the original code   matlab_old_try/  the original rough scripts, untouched (names changed to Baseline-200)
```

## Validation
* 25 MATLAB checks (`matlab/tests/run_tests.m`) and 16 Python tests: closed-form geometry (3220 km slant range @10°,
  SSO inclination, ergodic mean N_vis = N × cap fraction), DOP on a canonical geometry, orbit-lifetime sanity, collision-scan
  detects a bad Walker phasing, ISL reachability.
* **MATLAB ↔ Python parity**: all coverage / DOP / Doppler statistics agree to the printed precision
  (`run_tests` compares against `python/results/eval_proposed_*.json`).
* Not validated against an external propagator (STK/GMAT/SGP4) — secular-J2 circular orbits only. See *Limitations* in the report.

CI (`.github/workflows/ci.yml`) runs the Python tests on every push; the MATLAB job needs a MATLAB-enabled runner/licence.

License: not yet chosen (add a LICENSE file before publishing).
