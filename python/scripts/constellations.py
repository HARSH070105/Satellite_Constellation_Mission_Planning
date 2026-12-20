"""Manage constellation config files.   python scripts/constellations.py validate <file.json ...>"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vpnt import config
from vpnt.core import build

cmd, args = (sys.argv[1] if len(sys.argv) > 1 else ""), sys.argv[2:]
if cmd == "validate" and args:
    bad = 0
    for f in args:
        try:
            name, _, sh = config.load(f); print(f"OK   {f}: '{name}', {len(build(sh)['a'])} satellites in {len(sh)} shell(s)")
        except config.ConfigError as e:
            bad += 1; print(f"FAIL {e}")
    sys.exit(bad)
else:
    print(__doc__); sys.exit(2)
