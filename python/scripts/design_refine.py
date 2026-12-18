from pathlib import Path
import sys, json, random; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
from vpnt.search import *
random.seed(11)
def mk(p):
    sh=[Shell("SSO",3,p['s1'],1280,None,1,raan_span=180,ltan_hours=[6,10,14]),
        Shell("MID",p['P2'],p['S2'],1250,p['i2'],p['F2']),
        Shell("LOW",p['P3'],p['S3'],1220,p['i3'],p['F3'])]
    return sh
def score(p):
    r=quick(mk(p),masks=(15,))[15]
    f=2*r["core"]["pct4"]+r["ext"]["pct4"]+r["global"]["pct4"]+0.5*r["global"]["loc_worst"]+0.5*r["core"]["loc_worst"]+10*r["core"]["min"]
    return f,r
starts=[dict(s1=14,P2=6,S2=18,i2=65,F2=2,P3=5,S3=14,i3=30,F3=2),
        dict(s1=18,P2=8,S2=16,i2=60,F2=3,P3=4,S3=10,i3=25,F3=2),
        dict(s1=16,P2=10,S2=11,i2=60,F2=2,P3=5,S3=10,i3=25,F3=4)]
best=None
for st in starts:
    cur=st; fc,rc=score(cur)
    for it in range(14):
        c=dict(cur); k=random.choice(list(c))
        if k in('s1','S2','S3'): c[k]+=random.choice([-2,-1,1,2])
        elif k=='i2': c[k]+=random.choice([-5,5])
        elif k=='i3': c[k]+=random.choice([-5,5])
        elif k=='P2': c[k]=max(4,c[k]+random.choice([-1,1]))
        elif k=='P3': c[k]=max(3,c[k]+random.choice([-1,1]))
        else: c[k]=random.randrange(max(c['P2'] if k=='F2' else c['P3'],1))
        c['F2']%=c['P2']; c['F3']%=c['P3']
        T=3*c['s1']+c['P2']*c['S2']+c['P3']*c['S3']
        if not(205<=T<=222) or 3+c['P2']+c['P3']>15: continue
        f,r=score(c)
        if f>fc: cur,fc,rc=c,f,r
    T=3*cur['s1']+cur['P2']*cur['S2']+cur['P3']*cur['S3']
    print(round(fc,1),T,cur,{z:(round(rc[z]['pct4'],2),rc[z]['min'],round(rc[z]['loc_worst'],1)) for z in('core','ext','global','india')},flush=True)
    if best is None or fc>best[0]: best=(fc,cur)
json.dump(best[1],open(RES/"design_selection"/"best.json", "w"))
