"""Constellation config files (JSON) -> list[Shell].  Format: web/constellations/README.md (shared with the web viewer and MATLAB)."""
import json
from pathlib import Path
from .core import Shell

CONFIG_DIR = Path(__file__).resolve().parents[2] / "web" / "constellations"
CURRENT_DIR = Path(__file__).resolve().parents[2] / "data" / "current"      # TLE-derived "current state" configs (python/scripts/import_tle.py)


class ConfigError(ValueError):
    pass


def _num(d, key, where, lo=None, hi=None, default=None, integer=False):
    v = d.get(key, default)
    if v is None:
        raise ConfigError(f"{where}: missing '{key}'")
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ConfigError(f"{where}: '{key}' must be a number, got {v!r}")
    if integer and v != int(v):
        raise ConfigError(f"{where}: '{key}' must be an integer, got {v!r}")
    if (lo is not None and v < lo) or (hi is not None and v > hi):
        raise ConfigError(f"{where}: '{key}'={v} outside [{lo}, {hi}]")
    return int(v) if integer else float(v)


def _sat(x, where):
    """One explicit satellite -> (raan_deg, u_deg, ecc, argp_deg, alt_km, inc_deg). Either arg_lat_deg (circular) or mean_anomaly_deg + arg_perigee_deg + eccentricity."""
    raan = _num(x, "raan_deg", where)
    ecc = _num(x, "eccentricity", where, 0, 0.5, default=0.0) if "eccentricity" in x else 0.0
    argp = _num(x, "arg_perigee_deg", where, default=0.0)
    if "mean_anomaly_deg" in x:
        u = argp + _num(x, "mean_anomaly_deg", where)
    elif "arg_lat_deg" in x and ecc == 0 and argp == 0:
        u = _num(x, "arg_lat_deg", where)
    else:
        raise ConfigError(f"{where}: give 'arg_lat_deg' (circular) or 'mean_anomaly_deg' (+ 'arg_perigee_deg', 'eccentricity')")
    alt = _num(x, "altitude_km", where, 150, 60000) if "altitude_km" in x else None
    inc = _num(x, "inclination_deg", where, 0, 180) if "inclination_deg" in x else None
    return (raan, u, ecc, argp, alt, inc)


def parse(cfg):
    """Validate a config dict and return (name, note, shells)."""
    if not isinstance(cfg, dict) or not isinstance(cfg.get("shells"), list) or not cfg["shells"]:
        raise ConfigError("config needs a non-empty 'shells' list")
    shells = []
    for i, s in enumerate(cfg["shells"]):
        where = f"shell #{i + 1} ({s.get('name', '?')})"
        name = str(s.get("name", f"shell{i + 1}"))
        h = _num(s, "altitude_km", where, 150, 60000)
        inc = s.get("inclination_deg")
        if inc == "sso":
            inc = None
            import math
            a = 6378.137 + h
            if abs(-(2 * math.pi / (365.2422 * 86400)) / (1.5 * 1.08262668e-3 * (6378.137 / a) ** 2 * math.sqrt(398600.4418 / a ** 3))) > 1:
                raise ConfigError(f"{where}: no sun-synchronous inclination exists at {h} km")
        else:
            inc = _num(s, "inclination_deg", where, 0, 180)
        if "satellites" in s:
            sats = s["satellites"]
            if not isinstance(sats, list) or not sats:
                raise ConfigError(f"{where}: 'satellites' must be a non-empty list")
            custom = [_sat(x, where) for x in sats]
            shells.append(Shell(name, 1, len(custom), h, inc, custom=custom))
            continue
        P = _num(s, "planes", where, 1, 500, integer=True)
        S = _num(s, "sats_per_plane", where, 1, 500, integer=True)
        ltan = s.get("ltan_hours")
        if ltan is not None and (not isinstance(ltan, list) or len(ltan) != P):
            raise ConfigError(f"{where}: 'ltan_hours' must be a list with one entry per plane ({P})")
        keep = s.get("plane_indices")
        if keep is not None and (not isinstance(keep, list) or not keep or any(isinstance(k, bool) or not isinstance(k, int) or k < 0 or k >= P for k in keep)):
            raise ConfigError(f"{where}: 'plane_indices' must be a non-empty list of integers in [0, {P - 1}]")
        shells.append(Shell(name, P, S, h, inc, int(_num(s, "phasing", where, default=1)), _num(s, "raan_span_deg", where, 0, 360, default=360),
                            _num(s, "raan_offset_deg", where, default=0), [float(x) for x in ltan] if ltan else None,
                            _num(s, "phase_offset_deg", where, default=0), keep=sorted(set(keep)) if keep else None))
    return str(cfg.get("name", "unnamed")), str(cfg.get("note", "")), shells


def load(path):
    path = Path(path)
    try:
        return parse(json.loads(path.read_text()))
    except (json.JSONDecodeError, ConfigError) as e:
        raise ConfigError(f"{path}: {e}") from None


def discover(directory=None):
    """{stem: path} of all *.json configs in the shared directory (files starting with '_' or index.json skipped)."""
    d = Path(directory or CONFIG_DIR)
    return {p.stem: p for p in sorted(d.glob("*.json")) if not p.name.startswith("_") and p.name != "index.json"}


def resolve(name_or_path):
    """A path to a .json file, or the stem of a file in the shared directory."""
    p = Path(name_or_path)
    if p.suffix == ".json" and p.exists():
        return p
    found = discover().get(str(name_or_path))
    return found


def resolve_spec(spec):
    """'gps' | 'my.json' | 'gps+galileo+my.json' -> (name, shells). Parts are built-in names (defs.REGISTRY), config files or config-dir stems; '+' combines them
    (ideal receiver using all satellites with one mask; inter-system clock biases are ignored)."""
    from . import defs
    shells = []; seen = {}
    for part in spec.split("+"):
        sysid = defs.SYSTEM_OF.get(part)
        if sysid:
            if sysid in seen:
                raise ConfigError(f"'{seen[sysid]}' and '{part}' are two variants of the same system ({sysid}) - they overlap (same satellites counted twice); pick one")
            seen[sysid] = part
        if Path(part).exists() and Path(part).suffix == ".json":
            shells += load(part)[2]
        elif part in defs.REGISTRY:
            shells += defs.REGISTRY[part]()
        elif (cp := discover().get(part)):
            shells += load(cp)[2]
        else:
            raise ConfigError(f"unknown constellation '{part}' (built-ins: {', '.join(defs.REGISTRY)}; or a .json file)")
    return spec, shells


def _sat_dump(e):
    raan, u = e[0], e[1]; ecc = e[2] if len(e) > 2 and e[2] else 0.0; argp = e[3] if len(e) > 3 and e[3] else 0.0
    d = {"raan_deg": raan}
    if ecc or argp: d.update(eccentricity=ecc, arg_perigee_deg=argp, mean_anomaly_deg=u - argp)
    else: d["arg_lat_deg"] = u
    if len(e) > 4 and e[4] is not None: d["altitude_km"] = e[4]
    if len(e) > 5 and e[5] is not None: d["inclination_deg"] = e[5]
    return d


def dump(name, shells, note=""):
    """Inverse of parse(): Shell list -> config dict (so any built-in can be exported as an editable JSON file)."""
    out = []
    for s in shells:
        d = {"name": s.name, "altitude_km": s.h, "inclination_deg": "sso" if s.inc is None else s.inc}
        if s.custom:
            d["satellites"] = [_sat_dump(e) for e in s.custom]
        else:
            d.update(planes=s.P, sats_per_plane=s.S, phasing=s.F)
            if s.raan_span != 360: d["raan_span_deg"] = s.raan_span
            if s.raan_off: d["raan_offset_deg"] = s.raan_off
            if s.phase_off: d["phase_offset_deg"] = s.phase_off
            if s.ltan_hours: d["ltan_hours"] = list(s.ltan_hours)
            if s.keep is not None: d["plane_indices"] = list(s.keep)
        out.append(d)
    return {"name": name, "note": note, "shells": out}
