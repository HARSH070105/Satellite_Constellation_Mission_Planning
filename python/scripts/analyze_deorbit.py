from pathlib import Path
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
from vpnt.deorbit import *
from vpnt.core import *
res = []
print("h  | B | perigee25 dv25 | perigee5 dv5 | dv graveyard(2200) | dv spiral->450 | solar x3 perigee25")
for h in (1000, 1100, 1220, 1250, 1280, 1400, 1500):
    for B in (50, 25):
        p25 = perigee_for_lifetime(h, 25, B); p5 = perigee_for_lifetime(h, 5, B)
        p25h = perigee_for_lifetime(h, 25, B, solar=0.4)    # low solar activity = thinner air = worse case
        row = dict(h=h, B=B, perigee25=p25, dv25=dv_perigee_lower(h, p25), perigee5=p5, dv5=dv_perigee_lower(h, p5),
                   dv_grave=dv_raise(h, 2200), dv_spiral450=(np.sqrt(MU/(RE+h))-np.sqrt(MU/(RE+450)))*-1e3*-1,
                   perigee25_lowsolar=p25h, dv25_lowsolar=dv_perigee_lower(h, p25h))
        row["dv_spiral450"] = abs(np.sqrt(MU/(RE+h))-np.sqrt(MU/(RE+450)))*1e3
        res.append(row)
        print(h, B, round(p25), round(row["dv25"]), "|", round(p5), round(row["dv5"]), "|", round(row["dv_grave"]), "|", round(row["dv_spiral450"]), "|", round(p25h), round(row["dv25_lowsolar"]))
# mass cost for 150 kg sat
print("prop mass for 150kg sat, dv=dv5@1250,B=50:", [ (isp, round(prop_mass(150, [r for r in res if r['h']==1250 and r['B']==50][0]['dv5'], isp),2)) for isp in (220, 1500)])
json.dump(res, open(RES/"deorbit.json", "w"), indent=1)
