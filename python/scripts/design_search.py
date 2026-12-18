from pathlib import Path
import sys, json, random; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
from vpnt.search import *
random.seed(7)
H = 1250
rows = []
def mk(s1, P2, S2, i2, F2, P3, S3, i3, F3):
    sh = [Shell("sso", 3, s1, H, None, 1, raan_span=180, ltan_hours=[6, 10, 14]),
          Shell("mid", P2, S2, H, i2, F2)]
    if P3: sh.append(Shell("low", P3, S3, H, i3, F3))
    return sh
n = 0
while n < 160:
    s1 = random.choice([12, 14, 16, 18, 20])
    P2 = random.choice([6, 8, 10, 12]); S2 = random.choice(range(10, 20))
    i2 = random.choice([45, 50, 55, 60, 65]); F2 = random.randrange(P2)
    P3 = random.choice([0, 0, 3, 4, 5, 6]); S3 = random.choice(range(8, 16)); i3 = random.choice([25, 30, 35, 40]); F3 = random.randrange(max(P3,1))
    T = 3*s1 + P2*S2 + P3*S3
    if not (205 <= T <= 225): continue
    n += 1
    r = quick(mk(s1,P2,S2,i2,F2,P3,S3,i3,F3), masks=(15,))[15]
    rows.append(dict(s1=s1,P2=P2,S2=S2,i2=i2,F2=F2,P3=P3,S3=S3,i3=i3,F3=F3,T=T,planes=3+P2+P3,
        core4=r["core"]["pct4"], coremin=r["core"]["min"], coreloc=r["core"]["loc_worst"], coremean=r["core"]["mean"],
        ext4=r["ext"]["pct4"], g4=r["global"]["pct4"], gloc=r["global"]["loc_worst"], ind4=r["india"]["pct4"], indloc=r["india"]["loc_worst"], p5=r["core"]["p5"]))
json.dump(rows, open(RES/"design_selection"/"search.json", "w"))
rows.sort(key=lambda r: -(r["core4"]*2 + r["ext4"] + r["g4"] + r["indloc"]*0.5))
for r in rows[:12]: print({k:(round(v,1) if isinstance(v,float) else v) for k,v in r.items()})
