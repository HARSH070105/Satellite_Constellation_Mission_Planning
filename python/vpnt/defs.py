"""Constellation definitions. Assumptions are flagged in comments."""
from .core import Shell

def proposed():
    # TRISHELL (222 operational + 28 spares = 250):
    #  SSO  3 planes x 18 @1430 km, LTAN 06/10/14 h, Walker-star spread  -> polar + India dawn/day/afternoon passes
    #  MID  8 planes x 16 @1400 km, 55 deg, Walker delta F=3             -> 55N..20S + wide band
    #  LOW  4 planes x 10 @1370 km, 25 deg, Walker delta F=1 (F=0,2 COLLIDE) -> India / equatorial density
    # Shells are stacked 30 km apart: no two shells ever share an orbit radius.
    return [Shell("SSO", 3, 18, 1430, None, 1, raan_span=180, ltan_hours=[6, 10, 14]),
            Shell("MID", 8, 16, 1400, 55, 3),
            Shell("LOW", 4, 10, 1370, 25, 1)]

def trishell_phase(k):
    """Staged TRISHELL deployment (report, Phased deployment): 1 MVP = LOW x4 + MID x2 (72) | 2 regional = + MID x2 (104) | 3 core+ext = + MID x4 (168) | 4 global = + SSO x3 (222).
    MID planes chosen by exhaustive search for India coverage; they reproduce the report's phase table to ~0.2 points (e.g. phase 2: 99.5 / 88.7 % India >=4 sats at 10/15 deg)."""
    sso, mid, low = proposed()
    mid.keep = {1: [1, 3], 2: [1, 3, 5, 7]}.get(k)           # phases 3, 4: all eight MID planes
    return {1: [mid, low], 2: [mid, low], 3: [mid, low], 4: [sso, mid, low]}[k]

def vyomic_a(inc=38, F=1):   # 10 planes x 10 sats @1250 km, 38 deg (given); phasing F assumed
    return [Shell("VYO-A", 10, 10, 1250, inc, F)]

def vyomic_b(inc=65, F=1):   # 12 planes x 12 sats @1250 km, 65 deg (given)
    return [Shell("VYO-B", 12, 12, 1250, inc, F)]

def vyomic_244(inc_a=38, inc_b=65, F=1):
    """Vyomic architecture = BOTH constellations together: 10x10 + 12x12 = 244 sats @1250 km (inclinations 38/65 deg given; phasing assumed)."""
    return vyomic_a(inc_a, F) + vyomic_b(inc_b, F)

def xona(n53=14, n97=15):    # 12x53deg + 6x97deg @1080 km (user-provided); sats/plane ASSUMED (12*14+6*15=258, FCC total)
    return [Shell("XONA-MID", 12, n53, 1080, 53, 1),
            Shell("XONA-POL", 6, n97, 1080, 97, 1, raan_span=180)]

def old_vyompnt200():
    return [Shell("OLD200", 10, 20, 1250, 70, 4)]

def gps():
    # GPS nominal 24-slot constellation approximated as a 24/6/1 Walker delta: 6 planes x 4 sats, 55 deg, 20180 km.
    # (the real constellation has 31 operational sats in expandable, non-uniform slots -> ASSUMPTION: nominal uniform slots)
    return [Shell("GPS", 6, 4, 20180, 55, 1)]

def navic():
    # NavIC / IRNSS: 3 GEO (32.5E, 83E, 131.5E) + 4 IGSO (29 deg): two figure-8 ground tracks crossing the equator at 55E and 111.75E, 2 sats each,
    # 90 deg apart along the track, the two tracks staggered by another 90 deg. Epoch GMST=0: a sat at arg-lat u in a plane with RAAN W crosses the
    # equator (ECEF) at longitude W+u, so the second sat of a track is (W-90, u+90). Phasing is an ASSUMPTION (a 180 deg split puts the pair on top of each
    # other at every equator crossing and PDOP spikes there); nominal longitudes (real slots drift).
    h = 35786.0
    return [Shell("NavIC-GEO", 1, 3, h, 0.0, custom=[(0.0, 32.5), (0.0, 83.0), (0.0, 131.5)]),
            Shell("NavIC-IGSO", 2, 2, h, 29.0, custom=[(55.0, 0.0), (325.0, 90.0), (21.75, 90.0), (291.75, 180.0)])]

def galileo():     # 24/3/1 Walker, 56 deg, 23222 km (nominal 24 of the planned 30)
    return [Shell("GAL", 3, 8, 23222, 56, 1)]

def glonass():     # 24/3/1 Walker, 64.8 deg, 19130 km
    return [Shell("GLO", 3, 8, 19130, 64.8, 1)]

def beidou():      # BDS-3: 24 MEO (24/3/1, 55 deg, 21528 km) + 3 GEO (80E, 110.5E, 140E) + 3 IGSO (55 deg) on ONE ground track crossing the equator at 118E
    h = 35786.0
    return [Shell("BDS-MEO", 3, 8, 21528, 55, 1),
            Shell("BDS-GEO", 1, 3, h, 0.0, custom=[(0.0, 80.0), (0.0, 110.5), (0.0, 140.0)]),
            Shell("BDS-IGSO", 3, 1, h, 55.0, custom=[(118.0, 0.0), (358.0, 120.0), (238.0, 240.0)])]

def _qzo(n, centre_lon_deg, phase0=0.0, h=35786.0, inc=41.0, e=0.075, argp=270.0):
    """n QZO-type satellites (eccentric, inclined geosynchronous) on ONE ground track whose mean longitude is centre_lon_deg, equally spaced in time.
    Same-track rule for synchronous orbits: sat k has RAAN = W0 - d_k and mean anomaly M0 + d_k (d_k = 360 k / n + phase0). With perigee at argp=270 (southernmost) and
    M0=0 the track's mean longitude is W0 + 270, hence W0 = centre - 270."""
    W0 = centre_lon_deg - 270.0
    return [(W0 - d, argp + d, e, argp, None, inc) for d in (360.0 * k / n + phase0 for k in range(n))]

def qzss():
    # QZSS 4-satellite system: 3 QZO (e=0.075, 41 deg, perigee 270 deg -> apogee over the northern hemisphere, ground-track centre 135E) + 1 GEO (127E).
    # Nominal Keplerian values from the QZSS interface spec / public sources; the real satellites sit at ~139E (QZS-2,-4) and ~148E (QZS-1R) - see qzss_current.
    h = 35786.0
    return [Shell("QZSS-GEO", 1, 1, h, 0.0, custom=[(0.0, 127.0)]),
            Shell("QZSS-QZO", 3, 1, h, 41.0, custom=_qzo(3, 135.0))]

def qzss_7():
    # PLANNED 7-satellite system (Cabinet Office; per Wikipedia: 4 QZO + 2 GEO + 1 quasi-geostationary). ILLUSTRATIVE layout: 4 QZO equally spaced at 135E,
    # GEOs at 127E and 90.5E, quasi-GEO modelled as a plain GEO at 185E (the real one has a slight inclination/eccentricity).
    h = 35786.0
    return [Shell("QZSS-GEO", 1, 3, h, 0.0, custom=[(0.0, 127.0), (0.0, 90.5), (0.0, 185.0)]),
            Shell("QZSS-QZO", 4, 1, h, 41.0, custom=_qzo(4, 135.0))]

def qzss_11():
    # CONSIDERED 11-satellite system (late 2030s): the 7 above + 2 QZO around 90E + 2 QZO around 190E (Wikipedia). ILLUSTRATIVE (slot phasing assumed).
    h = 35786.0
    return qzss_7() + [Shell("QZSS-QZO-90E", 2, 1, h, 41.0, custom=_qzo(2, 90.0, 45.0)), Shell("QZSS-QZO-190E", 2, 1, h, 41.0, custom=_qzo(2, 190.0, 45.0))]

def iridium():
    # Iridium NEXT: 66/6/2 Walker star, 780 km, 86.4 deg (an LEO PNT-capable comms system; our metrics assume GNSS-like ranging from every satellite - idealised)
    return [Shell("IRIDIUM", 6, 11, 780, 86.4, 2, raan_span=180)]

REGISTRY = dict(trishell_p1=lambda: trishell_phase(1), trishell_p2=lambda: trishell_phase(2), trishell_p3=lambda: trishell_phase(3), qzss=qzss, qzss_7=qzss_7, qzss_11=qzss_11, iridium=iridium, gps=gps, navic=navic, galileo=galileo, glonass=glonass, beidou=beidou, proposed=proposed, vyomic_a=vyomic_a, vyomic_b=vyomic_b, vyomic_244=vyomic_244, xona=xona, old200=old_vyompnt200)


def proposed_var(h_mid=1250, i_mid=60, i_low=25, F2=7, F3=2, s1=18, P2=8, S2=16, P3=4, S3=10):
    """Parametric variant (altitude stack: SSO=h_mid+30, MID=h_mid, LOW=h_mid-30)."""
    return [Shell("SSO", 3, s1, h_mid + 30, None, 1, raan_span=180, ltan_hours=[6, 10, 14]),
            Shell("MID", P2, S2, h_mid, i_mid, F2), Shell("LOW", P3, S3, h_mid - 30, i_low, F3)]

# One physical system can be described by several variants (design / current / planned / staged). Using two of them together would count the same satellites twice,
# so combinations (config.resolve_spec, '+') accept at most ONE variant per system.
SYSTEM_OF = {"proposed": "trishell", "trishell_p1": "trishell", "trishell_p2": "trishell", "trishell_p3": "trishell", "vyomic_244": "vyomic", "vyomic_a": "vyomic", "vyomic_b": "vyomic",
             "xona": "xona", "iridium": "iridium", "gps": "gps", "gps_current": "gps", "galileo": "galileo", "galileo_current": "galileo", "glonass": "glonass", "glonass_current": "glonass",
             "beidou": "beidou", "beidou_current": "beidou", "navic": "navic", "navic_current": "navic", "qzss": "qzss", "qzss_7": "qzss", "qzss_11": "qzss", "qzss_current": "qzss"}


def _current(slug):
    def f():
        from . import config
        return config.load(config.CURRENT_DIR / f"{slug}.json")[2]
    f.__name__ = f"{slug}_current"; f.__doc__ = f"Real in-orbit {slug} satellites from the TLE snapshot in data/tle (see python/scripts/import_tle.py)"
    return f

for _s in ("gps", "glonass", "galileo", "beidou", "navic", "qzss"):
    REGISTRY[f"{_s}_current"] = _current(_s)


def from_name(name, inc=None):
    from . import config
    if "+" in name and not name.startswith("var:"):      # combine: 'gps+galileo', 'proposed+my.json'
        return config.resolve_spec(name)[1]
    if name not in REGISTRY and not name.startswith(("var:", "vyomic_244")) and (cp := config.resolve(name)):
        return config.load(cp)[2]
    if name.startswith("var:"):          # var:h_mid:i_mid:i_low:F2:F3
        a = name.split(":")[1:]
        return proposed_var(float(a[0]), float(a[1]), float(a[2]), int(a[3]), int(a[4]))
    if name.startswith("vyomic_244") and inc:
        return vyomic_244(inc, inc)
    if name.startswith("vyomic_244"):
        return vyomic_244()
    return REGISTRY[name](inc) if inc and name.startswith("vyomic") else REGISTRY[name]()
