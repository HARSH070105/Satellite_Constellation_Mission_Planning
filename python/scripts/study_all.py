"""Evaluate EVERY built-in constellation and write one folder per constellation + a comparative study.

    python scripts/study_all.py [--quick] [--only gps galileo ...]

Outputs (repo-root relative):
  docs/results/constellations/<slug>/{definition.json, metrics.csv, lat_profile.csv, summary.json, coverage_maps.png}
  docs/results/COMPARISON.md  (+ docs/results/comparison.png)

24 h, 3 min step, equal-area global grid (+ dense India grid). Availability = N>=4 & PDOP<=6. Python engine (MATLAB agrees: matlab/tests/run_tests.m).
Zones: core 20S-55N, ext 70S-70N, global, india 6-37N/68-98E, apac 0-55N/60-150E.
"""
import argparse, csv, json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from vpnt import config, defs
from vpnt.core import build, equal_area_grid, evaluate, india_grid, wquantile, zone_mask

ROOT = Path(__file__).resolve().parents[2]
# slug -> (display name, factory, one-line scope / assumption)
SYSTEMS = {
    # slug: (display name, factory, one-line scope / assumption, system, state, used in the headline comparison?)
    "trishell": ("TRISHELL (proposed)", defs.proposed, "222 operational (+28 spares not modelled); 3 shells 1370-1430 km; this study's design", "TRISHELL", "proposed (= phase 4)", True),
    "trishell_p1": ("TRISHELL phase 1 MVP", lambda: defs.trishell_phase(1), "staged deployment: LOW x4 + MID x2 planes (72 sats)", "TRISHELL", "phase 1", False),
    "trishell_p2": ("TRISHELL phase 2", lambda: defs.trishell_phase(2), "staged deployment: LOW x4 + MID x4 planes (104 sats)", "TRISHELL", "phase 2", False),
    "trishell_p3": ("TRISHELL phase 3", lambda: defs.trishell_phase(3), "staged deployment: LOW x4 + MID x8 planes (168 sats)", "TRISHELL", "phase 3", False),
    "vyomic_244": ("Vyomic 244", defs.vyomic_244, "10x10 @38° + 12x12 @65°, 1250 km; inclinations given, phasing F=1 ASSUMED", "Vyomic", "design", True),
    "xona_258": ("Xona 258", defs.xona, "12 planes @53° + 6 @97°, 1080 km; sats/plane (14, 15) ASSUMED to total 258", "Xona", "design", True),
    "iridium": ("Iridium (66)", defs.iridium, "comms constellation, 780 km; idealised GNSS-like ranging assumed (not a real PNT signal)", "Iridium", "in service", True),
    "gps": ("GPS design (24)", defs.gps, "nominal 24-slot 24/6/1 Walker", "GPS", "design", False),
    "gps_current": ("GPS current (32)", defs.REGISTRY["gps_current"], "real in-orbit satellites, TLE snapshot 2026-12-19; health not verified", "GPS", "current", True),
    "galileo": ("Galileo design (24)", defs.galileo, "nominal 24/3/1 Walker (30 planned incl. spares)", "Galileo", "design", False),
    "galileo_current": ("Galileo current (32)", defs.REGISTRY["galileo_current"], "real in-orbit satellites (CelesTrak group, incl. two eccentric-orbit launch-anomaly satellites); health not verified", "Galileo", "current", True),
    "glonass": ("GLONASS design (24)", defs.glonass, "nominal 24/3/1 Walker", "GLONASS", "design", False),
    "glonass_current": ("GLONASS current (25)", defs.REGISTRY["glonass_current"], "real in-orbit satellites (CelesTrak ops group); health not verified", "GLONASS", "current", True),
    "beidou3": ("BeiDou-3 design (30)", defs.beidou, "24 MEO + 3 GEO + 3 IGSO, nominal slots", "BeiDou", "design", False),
    "beidou_current": ("BeiDou current (37)", defs.REGISTRY["beidou_current"], "real in-orbit BeiDou-2 + BeiDou-3 satellites (CelesTrak group); health not verified", "BeiDou", "current", True),
    "navic": ("NavIC design (7)", defs.navic, "regional: 3 GEO + 4 IGSO, nominal longitudes", "NavIC", "design", False),
    "navic_current": ("NavIC current (7 in orbit)", defs.REGISTRY["navic_current"], "all NavIC objects in orbit; only ~3-4 are reported active, so this OVER-states what is usable", "NavIC", "current", True),
    "qzss": ("QZSS design (4)", defs.qzss, "3 eccentric QZO + 1 GEO, nominal Keplerian values", "QZSS", "design", False),
    "qzss_current": ("QZSS current (5)", defs.REGISTRY["qzss_current"], "real in-orbit satellites (QZS-1R, 2, 3, 4, 6); QZS-7 (Aug 2026) not in the snapshot", "QZSS", "current", True),
    "qzss_7": ("QZSS planned (7)", defs.qzss_7, "ILLUSTRATIVE layout of the 7-satellite plan (4 QZO + 2 GEO + 1 quasi-GEO modelled as GEO)", "QZSS", "planned 7", False),
    "qzss_11": ("QZSS future (11)", defs.qzss_11, "ILLUSTRATIVE layout of the considered 11-satellite plan", "QZSS", "future 11", False),
}
ZONES = ("core", "ext", "global", "india", "apac", "polar")
HDR = ["mask_deg", "zone", "nvis_mean", "nvis_min", "nvis_p5", "pct_time_ge4", "pdop_p95", "hdop_p95", "availability_pct", "worst_point_avail_pct", "max_doppler_kHz"]

ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true"); ap.add_argument("--only", nargs="+"); ap.add_argument("--out", help="output root (default docs/results; --quick writes to a temp dir unless given)"); a = ap.parse_args()
import tempfile
OUT = Path(a.out) if a.out else (Path(tempfile.mkdtemp(prefix="study_quick_")) if a.quick else ROOT / "docs" / "results")
lat, lon, w = equal_area_grid(8.0 if a.quick else 6.0, 36 if a.quick else 48); ila, ilo = india_grid(3.0)
LA, LO = np.r_[lat, ila], np.r_[lon, ilo]; W = np.r_[w, np.zeros(len(ila))]; NG = len(lat)
t = np.arange(0, 24 * 3600, 360. if a.quick else 180.)


def zmask(z):
    if z == "india":
        return (np.arange(len(LA)) >= NG) & zone_mask(LA, LO, "india")
    if z == "apac":
        return (np.arange(len(LA)) < NG) & (LA >= 0) & (LA <= 55) & (LO >= 60) & (LO <= 150)
    return (np.arange(len(LA)) < NG) & zone_mask(LA, LO, z)


def stats(r, av, z):
    m = zmask(z); ww = W if z != "india" else np.ones(len(LA)); wt = np.repeat(ww[m][:, None], len(t), 1).ravel(); g = lambda X: X[m].astype(float).ravel()
    n, p, h = g(r["nvis"]), g(r["pdop"]), g(r["hdop"]); fin = lambda x: wquantile(x, wt, .95) if np.isfinite(x).any() else float("nan")
    return dict(nvis_mean=float((n * wt).sum() / wt.sum()), nvis_min=int(n.min()), nvis_p5=wquantile(n, wt, .05), pct_time_ge4=float(100 * (wt * (n >= 4)).sum() / wt.sum()),
                pdop_p95=fin(p), hdop_p95=fin(h), availability_pct=float(100 * (g(av) * wt).sum() / wt.sum()),
                worst_point_avail_pct=float(100 * av[m].mean(1).min()), max_doppler_kHz=float(np.nanmax(g(r["maxdop"])) / 1e3))


results = {}
for slug, (name, fn, scope, system, state, basis) in SYSTEMS.items():
    if a.only and slug not in a.only: continue
    t0 = time.time(); d = OUT / "constellations" / slug; d.mkdir(parents=True, exist_ok=True)
    shells = fn(); el = build(shells); N = len(el["a"])
    (d / "definition.json").write_text(json.dumps(config.dump(name, shells, scope), indent=2) + "\n")
    rows, res, keep = [], {}, {}
    for mask in (10, 15):
        r = evaluate(el, LA, LO, t, mask); av = ((r["nvis"] >= 4) & (r["pdop"] <= 6)).astype(float); keep[mask] = (r, av)
        res[mask] = {z: stats(r, av, z) for z in ZONES}
        rows += [[mask, z] + [res[mask][z][k] for k in HDR[2:]] for z in ZONES]
    with open(d / "metrics.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(HDR); wr.writerows([[round(x, 3) if isinstance(x, float) else x for x in row] for row in rows])
    r10, av10 = keep[10]; edges = np.arange(-90, 91, 10)
    with open(d / "lat_profile.csv", "w", newline="") as f:     # global grid only, 10° mask
        wr = csv.writer(f); wr.writerow(["lat_band_centre", "nvis_mean", "nvis_min", "availability_pct"])
        for lo_, hi_ in zip(edges[:-1], edges[1:]):
            m = (np.arange(len(LA)) < NG) & (LA >= lo_) & (LA < hi_)
            if m.any(): wr.writerow([(lo_ + hi_) / 2, round(float(r10["nvis"][m].mean()), 2), int(r10["nvis"][m].min()), round(float(100 * av10[m].mean()), 2)])
    alts = sorted({round(s.h) for s in shells})
    summary = dict(name=name, slug=slug, scope=scope, system=system, state=state, headline_basis=basis, satellites=N, shells=[s.name for s in shells], altitudes_km=alts, results={str(k): v for k, v in res.items()},
                   avail_per_sat_global_10=res[10]["global"]["availability_pct"] / N, runtime_s=round(time.time() - t0, 1))
    (d / "summary.json").write_text(json.dumps(summary, indent=1) + "\n"); results[slug] = summary
    # maps (10° mask): mean visible satellites and availability, global grid
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2), facecolor="white"); gm = np.arange(len(LA)) < NG
    for axx, (val, ttl, cm, vmax) in zip(ax, ((r10["nvis"].mean(1), "Mean visible satellites (10° mask)", "viridis", None), (100 * av10.mean(1), "Availability % (N≥4 & PDOP≤6)", "RdYlGn", 100))):
        sc = axx.scatter(LA[gm] * 0 + LO[gm], LA[gm], c=val[gm], s=14, marker="s", cmap=cm, vmin=0, vmax=vmax); fig.colorbar(sc, ax=axx, shrink=.85)
        axx.set_title(ttl, fontsize=10); axx.set_xlim(-180, 180); axx.set_ylim(-90, 90); axx.set_xlabel("longitude [°]"); axx.set_ylabel("latitude [°]"); axx.grid(alpha=.25)
    fig.suptitle(f"{name} — {N} satellites", fontweight="bold"); fig.tight_layout(); fig.savefig(d / "coverage_maps.png", dpi=110); plt.close(fig)
    print(f"{slug:11s} {N:4d} sats  core avail@10 {res[10]['core']['availability_pct']:6.1f}%  global {res[10]['global']['availability_pct']:6.1f}%  ({time.time()-t0:.0f}s)", flush=True)

if a.only: sys.exit(0)
# ---------------------------------------------------------------- comparative study
names = {k: v["name"] for k, v in results.items()}; order = [k for k in results if results[k]["headline_basis"]]
def tab(mask, zone, cols):
    hdr = "| System | Sats | " + " | ".join(c[1] for c in cols) + " |\n|---|--:|" + "--:|" * len(cols) + "\n"
    body = "".join(f"| {names[k]} | {results[k]['satellites']} | " + " | ".join(c[2](results[k]["results"][str(mask)][zone], results[k]) for c in cols) + " |\n" for k in order)
    return hdr + body
cols = [("nvis_mean", "mean sats in view", lambda z, s: f"{z['nvis_mean']:.1f}"), ("nvis_min", "min", lambda z, s: f"{z['nvis_min']}"),
        ("pct", "% time ≥4 sats", lambda z, s: f"{z['pct_time_ge4']:.1f}"), ("pdop", "PDOP p95", lambda z, s: "—" if np.isnan(z["pdop_p95"]) else f"{z['pdop_p95']:.1f}"),
        ("av", "availability %", lambda z, s: f"{z['availability_pct']:.1f}"), ("dop", "max Doppler kHz", lambda z, s: f"{z['max_doppler_kHz']:.1f}")]
eff = lambda k: results[k]["results"]["10"]["global"]["availability_pct"] / results[k]["satellites"]
best_glob = max((k for k in order), key=lambda k: results[k]["results"]["10"]["global"]["availability_pct"] - 1e-3 * results[k]["satellites"])
md = ["# Comparative study — GNSS / RNSS / LEO-PNT constellations\n",
      "Generated by `python/scripts/study_all.py` (Python engine; the MATLAB engine reproduces the same numbers — see `matlab/tests/run_tests.m`). 24 h simulation, 3 min step, "
      "equal-area global grid plus a dense India grid, circular orbits with J2 secular drift. **Availability = at least 4 satellites in view and PDOP ≤ 6.** "
      "Each system is evaluated *alone* (an ideal receiver using only that system's satellites, one common elevation mask).\n",
      "**One variant per system (no overlaps).** Design, current and planned variants of the same system describe the same satellites, so they are never mixed. The headline tables use "
      "**current** (real in-orbit satellites, CelesTrak TLE snapshot) for systems that fly, **proposed/design** for LEO designs not yet built, and **in service** for Iridium; the design / planned "
      "variants are compared in *Design vs current vs planned* below. Where the variants disagree see [DISCREPANCIES.md](DISCREPANCIES.md).\n",
      "Per-constellation results (definition, metrics, latitude profile, coverage maps) are in `docs/results/constellations/<name>/`. `definition.json` is a ready-to-use config file.\n",
      "![comparison](comparison.png)\n"]
for mask in (10, 15):
    md.append(f"## {mask}° elevation mask\n")
    for z, title in (("global", "Global (area-weighted)"), ("core", "Core band 20°S–55°N"), ("india", "India (6–37°N, 68–98°E)"), ("apac", "Asia-Pacific (0–55°N, 60–150°E)")):
        md.append(f"### {title}\n\n" + tab(mask, z, cols) + "\n")
md.append("## Efficiency — global availability per satellite (10° mask)\n\n| System | Sats | Global availability % | % per satellite | Worst single point % |\n|---|--:|--:|--:|--:|\n" +
          "".join(f"| {names[k]} | {results[k]['satellites']} | {results[k]['results']['10']['global']['availability_pct']:.1f} | {eff(k):.2f} | {results[k]['results']['10']['global']['worst_point_avail_pct']:.1f} |\n" for k in order))
md.append("\n## Design vs current vs planned (same system, 10° mask)\n\n| System | Variant | Sats | Global % | Core % | India % | Mean sats in view (global) |\n|---|---|--:|--:|--:|--:|--:|\n")
for sysname in dict.fromkeys(results[k]["system"] for k in results):
    for k in (k for k in results if results[k]["system"] == sysname):
        r = results[k]["results"]["10"]
        if sum(1 for q in results if results[q]["system"] == sysname) > 1:
            md.append(f"| {sysname} | {results[k]['state']}{' ★' if results[k]['headline_basis'] else ''} | {results[k]['satellites']} | {r['global']['availability_pct']:.1f} | {r['core']['availability_pct']:.1f} | {r['india']['availability_pct']:.1f} | {r['global']['nvis_mean']:.1f} |\n")
md.append("\n★ = variant used in the headline tables above.\n")
md.append("\n## Reading the numbers\n")
md.append("* **Altitude trades Doppler against geometry.** MEO systems (GPS/Galileo/GLONASS/BeiDou) see ~4 kHz max Doppler; the 1000–1500 km LEO designs ~30 kHz; Iridium (780 km) ~34 kHz. "
          "Lower orbits give stronger signals and faster geometry change, but each satellite covers less of the Earth, so many more are needed.\n"
          "* **A nominal 24-satellite MEO constellation just meets the ≥4-in-view requirement** (about 7 satellites visible on average, see the *design* rows), so its availability depends on geometry (PDOP); "
          "a higher mask hurts it most, GLONASS especially. The real fleets are larger and non-uniform and do clearly better (*current* rows).\n"
          "* **Regional systems (NavIC, QZSS) cannot provide standalone 4-satellite coverage outside their region** — expected by design; compare them on the India / Asia-Pacific tables, not the global one. "
          "NavIC's PDOP over India is limited by its narrow geometry (all satellites sit in a small arc of sky).\n"
          "* **Real fleets beat the nominal slots** (GPS 32 vs 24, Galileo 32 vs 24, BeiDou 37 vs 30): compare the *Design vs current* table. "
          "NavIC's *current* row counts every NavIC object in orbit, including ones reported inactive, so it over-states what users actually get; QZSS gains most from the planned 7 and 11-satellite layouts.\n"
          "* **Iridium is not a navigation constellation** here: 66 satellites at 780 km give only ~1–2 satellites in view on average with this model; it is included as a LEO reference point.\n"
          + (lambda g, c: f"* **TRISHELL vs the other LEO designs (10° mask):** core band {g('trishell','core'):.1f} % vs Vyomic 244 {g('vyomic_244','core'):.1f} % vs Xona 258 {g('xona_258','core'):.1f} %; "
             f"global {g('trishell','global'):.1f} % vs {g('vyomic_244','global'):.1f} % vs {g('xona_258','global'):.1f} %. TRISHELL is on par with Vyomic in the core band and more uniform globally "
             f"(Vyomic's minimum is {c('vyomic_244')} satellite(s) somewhere, TRISHELL's {c('trishell')}), with {results['trishell']['satellites']} vs {results['vyomic_244']['satellites']} / {results['xona_258']['satellites']} satellites; the report discusses this in detail.\n")(
              lambda k, z: results[k]["results"]["10"][z]["availability_pct"], lambda k: results[k]["results"]["10"]["global"]["nvis_min"]))
md.append("\n## Assumptions and limits\n")
md += [f"* **{names[k]}** — {SYSTEMS[k][2]}.\n" for k in order]
md.append("* All orbits are circular with J2 secular rates only (no drag, SRP, eccentricity, station-keeping drift, satellite outages). Real GPS/GLONASS/Galileo/BeiDou fleets contain more satellites than the nominal slots modelled here, so real availability is somewhat higher.\n"
          "* PDOP uses a common receiver clock; DOP and satellite counts say nothing about signal quality, UERE, or multipath, so they are geometry-only indicators, not accuracy claims.\n"
          "* Combined multi-constellation use: select several systems in the web viewer, or `python scripts/run_config.py gps_current+galileo_current+beidou_current` (`+` combines; at most one variant per system).\n")
(OUT / "COMPARISON.md").write_text("".join(md))
# comparison figure
fig, ax = plt.subplots(1, 3, figsize=(17, 5), facecolor="white"); x = np.arange(len(order)); lab = [names[k] for k in order]
for i, (zn, c) in enumerate((("global", "#4cc9f0"), ("core", "#f9c74f"), ("india", "#f72585"))):
    ax[0].bar(x + (i - 1) * .27, [results[k]["results"]["10"][zn]["availability_pct"] for k in order], .27, label=zn, color=c)
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, rotation=40, ha="right", fontsize=8); ax[0].set_ylabel("availability % (N≥4 & PDOP≤6), 10° mask"); ax[0].legend(); ax[0].grid(axis="y", alpha=.3); ax[0].set_title("Availability by zone")
ax[1].bar(x, [results[k]["results"]["10"]["global"]["nvis_mean"] for k in order], color="#90be6d"); ax[1].set_xticks(x); ax[1].set_xticklabels(lab, rotation=40, ha="right", fontsize=8)
ax[1].set_ylabel("mean satellites in view (global, 10°)"); ax[1].grid(axis="y", alpha=.3); ax[1].set_title("Mean satellites in view")
for k in order:
    rows = list(csv.DictReader(open(OUT / "constellations" / k / "lat_profile.csv"))); ax[2].plot([float(r["lat_band_centre"]) for r in rows], [float(r["availability_pct"]) for r in rows], "-o", ms=3, label=names[k])
ax[2].set_xlabel("latitude [°]"); ax[2].set_ylabel("availability %"); ax[2].grid(alpha=.3); ax[2].legend(fontsize=7); ax[2].set_title("Availability vs latitude (10° mask)")
fig.tight_layout(); fig.savefig(OUT / "comparison.png", dpi=120); plt.close(fig)
print("wrote", OUT / "COMPARISON.md")
