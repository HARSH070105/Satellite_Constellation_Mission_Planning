"""Turn a TLE snapshot (data/tle/*.tle, CelesTrak) into 'current state' constellation configs (data/current/*.json) and the web bundle (web/js/current.js).

    python scripts/import_tle.py [--fetch]

Every satellite becomes an explicit (eccentric) satellite with its own altitude / inclination, propagated from its TLE epoch to ONE common instant T0 (the latest epoch) with the
engine's J2-secular rates, then expressed in the engine's frame (GMST = 0 at t = 0, so RAAN_engine = RAAN_ECI(T0) - GMST(T0)). Simulation time t = 0 is therefore T0.
Limits: mean TLE elements treated as osculating, Kozai mean motion used for the semi-major axis (sub-km to ~km errors), no drag/SRP/manoeuvres, satellite health NOT filtered
(except by CelesTrak's own group membership).
"""
import argparse, json, math, subprocess, sys, urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vpnt.core import RE, MU, rates_full

ROOT = Path(__file__).resolve().parents[2]; TLE = ROOT / "data" / "tle"; OUT = ROOT / "data" / "current"
GROUPS = ["gps-ops", "glo-ops", "galileo", "beidou", "gnss"]


def parse_tles(path):
    L = [l.rstrip("\n") for l in open(path) if l.strip()]; out = []
    for i in range(0, len(L) - 2, 3):
        n, l1, l2 = L[i].strip(), L[i + 1], L[i + 2]
        yy, day = int(l1[18:20]), float(l1[20:32]); year = 2000 + yy if yy < 57 else 1900 + yy
        ep = datetime(year, 1, 1, tzinfo=timezone.utc) + timedelta(days=day - 1)
        out.append(dict(name=n, epoch=ep, inc=float(l2[8:16]), raan=float(l2[17:25]), e=float("0." + l2[26:33].strip()), argp=float(l2[34:42]), M=float(l2[43:51]), n=float(l2[52:63])))
    return out


def jd(dt):
    return dt.timestamp() / 86400.0 + 2440587.5


def gmst_deg(dt):
    d = jd(dt) - 2451545.0; T = d / 36525.0
    return (280.46061837 + 360.98564736629 * d + 0.000387933 * T * T - T ** 3 / 38710000.0) % 360.0


def to_engine(s, T0):
    """TLE record -> dict of engine elements at T0."""
    a = (MU / (s["n"] * 2 * math.pi / 86400.0) ** 2) ** (1 / 3); inc = math.radians(s["inc"]); dt = (T0 - s["epoch"]).total_seconds()
    rd, wd, _ = rates_full(a, inc, s["e"])
    raan_eci = s["raan"] + math.degrees(rd) * dt; argp = (s["argp"] + math.degrees(wd) * dt) % 360; M = (s["M"] + s["n"] * 360.0 * dt / 86400.0) % 360
    return dict(raan_deg=round((raan_eci - gmst_deg(T0)) % 360, 4), eccentricity=round(s["e"], 6), arg_perigee_deg=round(argp, 4), mean_anomaly_deg=round(M, 4),
                altitude_km=round(a - RE, 2), inclination_deg=round(s["inc"], 4), _a=a)


def classify(sats, T0, system, per_sat, label):
    """Group engine elements into shells: MEO vs GEO/IGSO, or one shell per satellite (small regional systems)."""
    recs = [(s["name"], to_engine(s, T0)) for s in sats]; shells = []
    if per_sat:
        for n, r in recs:
            nm = n.split("(")[0].strip().replace(" ", "")
            shells.append(dict(name=nm, altitude_km=r["altitude_km"], inclination_deg=r["inclination_deg"], satellites=[{k: v for k, v in r.items() if not k.startswith("_")}]))
    else:
        for cls, sel in (("MEO", lambda r: r["_a"] < 40000), ("GSO", lambda r: r["_a"] >= 40000)):
            sub = [r for _, r in recs if sel(r)]
            if sub:
                shells.append(dict(name=f"{label}-{cls}" if len({"MEO" if r["_a"] < 40000 else "GSO" for _, r in recs}) > 1 else label,
                                   altitude_km=round(sum(r["altitude_km"] for r in sub) / len(sub), 1), inclination_deg=round(sum(r["inclination_deg"] for r in sub) / len(sub), 2),
                                   satellites=[{k: v for k, v in r.items() if not k.startswith("_")} for r in sub]))
    return shells


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--fetch", action="store_true"); a = ap.parse_args()
    if a.fetch:
        for g in GROUPS:
            urllib.request.urlretrieve(f"https://celestrak.org/NORAD/elements/gp.php?GROUP={g}&FORMAT=tle", TLE / f"{g}.tle")
    gps = [s for s in parse_tles(TLE / "gps-ops.tle") if s["name"].startswith("GPS")]
    glo = parse_tles(TLE / "glo-ops.tle"); gal = [s for s in parse_tles(TLE / "galileo.tle") if "GALILEO" in s["name"] or "GSAT" in s["name"]]
    bds = parse_tles(TLE / "beidou.tle"); gnss = parse_tles(TLE / "gnss.tle")
    nav = [s for s in gnss if any(k in s["name"] for k in ("IRNSS", "NVS"))]; qzs = [s for s in gnss if "QZS" in s["name"]]
    systems = [("gps", "GPS", gps, False), ("glonass", "GLONASS", glo, False), ("galileo", "Galileo", gal, False), ("beidou", "BeiDou", bds, False), ("navic", "NavIC", nav, True), ("qzss", "QZSS", qzs, True)]
    T0 = max(s["epoch"] for _, _, ss, _ in systems for s in ss); stamp = T0.strftime("%Y-%m-%d %H:%M UTC")
    OUT.mkdir(exist_ok=True); bundle = {}
    for slug, label, ss, per in systems:
        shells = classify(ss, T0, slug, per, label); n = sum(len(sh["satellites"]) for sh in shells)
        cfg = {"name": f"{label} — current ({n} in orbit)", "system": label, "state": "current", "snapshot_utc": stamp,
               "note": f"{n} satellites from the CelesTrak TLE snapshot of {T0:%Y-%m-%d} (positions propagated to {stamp} = simulation t=0). Satellite health is NOT verified — "
                       + ("each satellite is its own shell: switch off the ones that are not usable." if per else "treat as 'in orbit', not 'usable'."),
               "shells": shells}
        (OUT / f"{slug}.json").write_text(json.dumps(cfg, indent=1) + "\n"); bundle[slug] = cfg; print(f"{slug:8s} {n:3d} satellites, {len(shells)} shell(s)")
    (ROOT / "web" / "js" / "current.js").write_text("/* GENERATED by python/scripts/import_tle.py from data/tle (CelesTrak snapshot) - do not edit */\nwindow.VP_CURRENT = " + json.dumps(list(bundle.values())) + ";\n")
    print("snapshot T0 =", stamp)


main()
