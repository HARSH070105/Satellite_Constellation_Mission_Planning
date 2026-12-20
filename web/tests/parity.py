"""Check that web/js/core.js reproduces the Python engine (python/vpnt) to ~1e-9.
Needs Google Chrome (headless) — run from repo root:  python3 web/tests/parity.py"""
import json, os, re, subprocess, sys, tempfile
import numpy as np
root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(root, "python"))
from vpnt import defs
from vpnt.core import build, evaluate, propagate

CHROME = os.environ.get("CHROME", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
from vpnt import config
CASES = [("TRISHELL (proposed, 222)", defs.proposed), ("Vyomic 244", defs.vyomic_244), ("Xona 258", defs.xona), ("GPS (24 nominal)", defs.gps), ("NavIC / IRNSS (7)", defs.navic),
         ("Galileo (24 nominal)", defs.galileo), ("GLONASS (24 nominal)", defs.glonass), ("BeiDou-3 (30)", defs.beidou), ("QZSS (4)", defs.qzss), ("QZSS 7-sat plan", defs.qzss_7), ("QZSS 11-sat plan", defs.qzss_11), ("Iridium (66, LEO)", defs.iridium), ("TRISHELL phase 1 MVP (72)", lambda: defs.trishell_phase(1)), ("TRISHELL phase 2 (104)", lambda: defs.trishell_phase(2)), ("TRISHELL phase 3 (168)", lambda: defs.trishell_phase(3))]
TEMPLATE = os.path.join(root, "web", "constellations", "_template.json")     # also checks the JSON config path (JS fromConfig vs Python config.load)
CURRENT = {s: (lambda s=s: config.load(os.path.join(root, "data", "current", s + ".json"))[2]) for s in ("gps", "glonass", "galileo", "beidou", "navic", "qzss")}
for s_, fn_ in CURRENT.items(): CASES.append(("current:" + s_, fn_))
CASES.append(("template.json", lambda: config.load(TEMPLATE)[2]))
CFG = json.load(open(TEMPLATE))
CURRENT_JSON = {s: json.load(open(os.path.join(root, 'data', 'current', s + '.json'))) for s in ('gps', 'glonass', 'galileo', 'beidou', 'navic', 'qzss')}
T, LAT, LON, MASK = 12345.0, 13.03, 77.57, 10.0
page = f"""<script src="file://{root}/web/js/core.js"></script><pre id=o></pre><script>
const CFG={json.dumps(CFG)};const CUR={json.dumps(CURRENT_JSON)};
const o={{}};const all={{...VP.CONSTELLATIONS,'template.json':VP.fromConfig(CFG),...Object.fromEntries(Object.entries(CUR).map(([k,v])=>['current:'+k,VP.fromConfig(v)]))}};for(const k of Object.keys(all)){{const el=VP.build(all[k].shells);
const g=VP.toECEF(VP.propagateECI(el,{T}),{T}),v=VP.userView(g,{LAT},{LON},{MASK});
o[k]={{N:el.N,nvis:v.nvis,pdop:v.pdop,hdop:v.hdop,vdop:v.vdop,tdop:v.tdop,maxdop:v.maxDopplerHz,p:Array.from(g.pos.slice(0,Math.min(30,g.pos.length)))}}}}
document.getElementById('o').textContent=JSON.stringify(o);</script>"""
with tempfile.TemporaryDirectory() as d:
    f = os.path.join(d, "t.html"); open(f, "w").write(page)
    html = subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--allow-file-access-from-files", "--virtual-time-budget=3000", "--dump-dom", "file://" + f],
                          capture_output=True, text=True).stdout
js = json.loads(re.search(r'<pre id="o">(.*?)</pre>', html, re.S).group(1))
bad = 0
for name, fn in CASES:
    el = build(fn()); r = evaluate(el, np.array([LAT]), np.array([LON]), np.array([T]), MASK)
    p, _ = propagate(el, np.array([T])); j = js[name]
    errs = dict(N=abs(j["N"] - len(el["a"])), nvis=abs(j["nvis"] - r["nvis"][0, 0]), pos=np.abs(np.array(j["p"]).reshape(-1, 3) - p[:len(j["p"]) // 3, :, 0]).max())
    for q in ("pdop", "hdop", "vdop", "tdop", "maxdop"):
        a, b = (np.nan if j[q] is None else j[q]), r[q][0, 0]     # NaN (fewer than 4 sats) serialises to null
        errs[q] = 0.0 if np.isnan(a) and np.isnan(b) else abs(a - b) / max(1.0, abs(b))
    ok = max(errs.values()) < 1e-8; bad += not ok
    print(f"{'OK ' if ok else 'FAIL'} {name:26s} max err {max(errs.values()):.2e}")
sys.exit(bad)
