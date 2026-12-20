"""Headless-Chrome smoke test of the web viewer: page loads, no uncaught errors, every built-in constellation builds and is evaluated,
a user JSON config can be added, and a bad one is rejected with a message.   python3 web/tests/smoke.py   (env CHROME=path to chrome)"""
import functools, http.server, json, os, re, subprocess, sys, tempfile, threading
root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CHROME = os.environ.get("CHROME") or next((c for c in ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", "google-chrome", "google-chrome-stable", "chromium", "chromium-browser")
                                           if os.path.exists(c) or subprocess.run(["which", c], capture_output=True).returncode == 0), None)
if not CHROME: sys.exit("no Chrome found (set CHROME=...)")
srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(type("Q", (http.server.SimpleHTTPRequestHandler,), {"log_message": lambda *a: None}), directory=root))
threading.Thread(target=srv.serve_forever, daemon=True).start(); base = f"http://127.0.0.1:{srv.server_port}/"
flags = ["--headless=new", "--no-sandbox", "--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--window-size=1400,1000", "--virtual-time-budget=8000", "--enable-logging=stderr", "--v=0"]


def dom(url):
    r = subprocess.run([CHROME, *flags, "--dump-dom", url], capture_output=True, text=True, timeout=120)
    errs = [l for l in r.stderr.splitlines() if "Uncaught" in l or ("CONSOLE" in l and "error" in l.lower() and "GPU" not in l and "gpu" not in l)]
    return r.stdout, errs


fails = 0
def check(name, ok, info=""):
    global fails; fails += (not ok); print(("PASS " if ok else "FAIL ") + name + (f"  [{info}]" if info else ""))

names = re.findall(r'^    "([^"]+)": \{$', open(os.path.join(root, "js", "core.js")).read(), re.M)
names += [json.load(open(os.path.join(root, "..", "data", "current", f)))["name"] for f in sorted(os.listdir(os.path.join(root, "..", "data", "current"))) if f.endswith(".json")]
for n in names:
    html, errs = dom(base + "?c=" + n.replace(" ", "%20").replace("/", "%2F") + "&mask=10")
    m = re.search(r'<div class="kv"><b class="[^"]*">(\d+)</b><span>satellites in view', html)
    check(f"built-in '{n}' loads and is evaluated", bool(m) and not errs, f"{m.group(1) + ' in view' if m else 'no telemetry'}{'; ' + errs[0][:120] if errs else ''}")
# user config path (?config=) good and bad
with tempfile.TemporaryDirectory() as d:
    good = {"name": "SmokeTest", "shells": [{"name": "A", "planes": 2, "sats_per_plane": 3, "altitude_km": 1000, "inclination_deg": 60}]}
    bad = {"name": "Bad", "shells": [{"planes": 2, "sats_per_plane": 0, "altitude_km": 1000, "inclination_deg": 60}]}
    for fn, o in (("good.json", good), ("bad.json", bad)):
        json.dump(o, open(os.path.join(root, "_smoke_" + fn), "w"))
    try:
        html, errs = dom(base + "?config=_smoke_good.json"); check("user config via ?config= is added and selected", "SmokeTest" in html and not errs)
        html, errs = dom(base + "?c=GPS%20(24%20nominal)%7CGPS%20%E2%80%94%20current%20(32%20in%20orbit)"); check("two variants of the same system are not combined (one per system)", "<b>1</b> selected" in html)
        html, errs = dom(base + "?config=_smoke_bad.json"); check("invalid user config shows an error message", 'id="msg" class="bad"' in html or "outside [1, 500]" in html)
    finally:
        for fn in ("good.json", "bad.json"): os.remove(os.path.join(root, "_smoke_" + fn))
srv.shutdown(); sys.exit(1 if fails else 0)
