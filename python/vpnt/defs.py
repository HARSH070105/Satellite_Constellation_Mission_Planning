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

REGISTRY = dict(proposed=proposed, vyomic_a=vyomic_a, vyomic_b=vyomic_b, vyomic_244=vyomic_244, xona=xona, old200=old_vyompnt200)


def proposed_var(h_mid=1250, i_mid=60, i_low=25, F2=7, F3=2, s1=18, P2=8, S2=16, P3=4, S3=10):
    """Parametric variant (altitude stack: SSO=h_mid+30, MID=h_mid, LOW=h_mid-30)."""
    return [Shell("SSO", 3, s1, h_mid + 30, None, 1, raan_span=180, ltan_hours=[6, 10, 14]),
            Shell("MID", P2, S2, h_mid, i_mid, F2), Shell("LOW", P3, S3, h_mid - 30, i_low, F3)]

def from_name(name, inc=None):
    if name.startswith("var:"):          # var:h_mid:i_mid:i_low:F2:F3
        a = name.split(":")[1:]
        return proposed_var(float(a[0]), float(a[1]), float(a[2]), int(a[3]), int(a[4]))
    if name.startswith("vyomic_244") and inc:
        return vyomic_244(inc, inc)
    if name.startswith("vyomic_244"):
        return vyomic_244()
    return REGISTRY[name](inc) if inc and name.startswith("vyomic") else REGISTRY[name]()
