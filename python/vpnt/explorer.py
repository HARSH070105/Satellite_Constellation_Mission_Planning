"""Interactive PNT explorer (matplotlib): 3D globe + skyplot + live DOP/Doppler telemetry.

    python -m vpnt.explorer                       # interactive window
    python -m vpnt.explorer --snapshot out.png    # headless single frame
"""
import argparse
import numpy as np
from . import defs
from .core import RE, build, evaluate, propagate, user_frame

LOCATIONS = {"Bengaluru": (13.03, 77.57), "New Delhi": (28.61, 77.21), "Port Blair": (11.62, 92.73), "London": (51.5, -0.12),
             "Equator (0,0)": (0.0, 0.0), "Svalbard": (78.2, 15.6), "South Pole": (-89.9, 0.0), "Singapore": (1.35, 103.8)}
CONSTELLATIONS = {"TRISHELL": defs.proposed, "Xona 258": defs.xona, "Vyomic 244": defs.vyomic_244, "GPS 24": defs.gps, "NavIC 7": defs.navic,
                  "Galileo 24": defs.galileo, "GLONASS 24": defs.glonass, "BeiDou-3 30": defs.beidou,
                  "QZSS 4 (circular approx.)": defs.qzss, "Iridium 66": defs.iridium}


def add_config(path):
    """Register a config file (see web/constellations/README.md) in the explorer's constellation list."""
    from . import config
    name, _, shells = config.load(path)
    CONSTELLATIONS[name] = lambda: shells
    return name


def frame_data(el, t, lat, lon, mask):
    pos, _ = propagate(el, np.array([t]))
    pos = pos[:, :, 0]
    up, east, north = user_frame(np.array([lat]), np.array([lon]))
    Pu = RE * up[0]
    d = pos - Pu
    rng = np.linalg.norm(d, axis=1)
    u = d / rng[:, None]
    el_deg = np.degrees(np.arcsin(np.clip(u @ up[0], -1, 1)))
    az = np.degrees(np.arctan2(u @ east[0], u @ north[0])) % 360
    vis = el_deg >= mask
    r = evaluate(el, np.array([lat]), np.array([lon]), np.array([t]), mask)
    return pos, Pu, vis, el_deg, az, r


def run(snapshot=None, constellation="TRISHELL", location="Bengaluru", mask=10.0, t0=0.0):
    import matplotlib
    if snapshot:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, RadioButtons, Button
    state = dict(el=build(CONSTELLATIONS[constellation]()), cname=constellation, loc=location, mask=mask, t=t0, playing=False)
    fig = plt.figure(figsize=(14, 7.5), facecolor="w")
    ax3 = fig.add_axes([0.02, 0.22, 0.52, 0.74], projection="3d")
    axp = fig.add_axes([0.58, 0.45, 0.36, 0.48], projection="polar")
    txt = fig.text(0.58, 0.22, "", family="monospace", fontsize=10, va="bottom")
    u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 40), np.linspace(0, np.pi, 20))

    def redraw():
        lat, lon = LOCATIONS[state["loc"]]
        pos, Pu, vis, eld, az, r = frame_data(state["el"], state["t"], lat, lon, state["mask"])
        ax3.cla()
        ax3.plot_surface(RE * np.cos(u) * np.sin(v), RE * np.sin(u) * np.sin(v), RE * np.cos(v), color="#cde0f5", alpha=0.85, linewidth=0)
        ax3.scatter(*pos[~vis].T, s=8, c="0.6")
        ax3.scatter(*pos[vis].T, s=40, c="#1aa633")
        ax3.scatter(*Pu, s=120, c="r", marker="*")
        for p in pos[vis]:
            ax3.plot(*zip(Pu, p), c="#1aa633", alpha=0.5, lw=0.8)
        lim = np.linalg.norm(pos, axis=1).max()
        ax3.set_xlim(-lim, lim); ax3.set_ylim(-lim, lim); ax3.set_zlim(-lim, lim); ax3.set_box_aspect((1, 1, 1))
        ax3.set_title(f"{state['cname']} | t = {int(state['t']//3600):02d}:{int(state['t']%3600//60):02d} | {state['loc']} | mask {state['mask']}°")
        axp.cla(); axp.set_theta_zero_location("N"); axp.set_theta_direction(-1); axp.set_rlim(0, 90); axp.set_rticks([0, 30, 60, 90])
        axp.set_yticklabels(["90", "60", "30", "0"]); axp.scatter(np.radians(az[vis]), 90 - eld[vis], s=90, c="#1aa633", edgecolor="k")
        axp.set_title("Skyplot (azimuth / elevation)")
        g = lambda k: float(r[k][0, 0])
        txt.set_text(f"Visible sats : {int(r['nvis'][0,0])}\nPDOP {g('pdop'):.2f}  HDOP {g('hdop'):.2f}\nVDOP {g('vdop'):.2f}  TDOP {g('tdop'):.2f}\n"
                     f"Max |Doppler| L1 : {g('maxdop')/1e3:.1f} kHz\nDoppler rate : {g('maxdopdot'):.0f} Hz/s\nBest elevation : {eld[vis].max() if vis.any() else float('nan'):.1f}°")
        fig.canvas.draw_idle()

    if snapshot:
        redraw(); fig.savefig(snapshot, dpi=130); plt.close(fig); return snapshot
    sl = Slider(fig.add_axes([0.08, 0.12, 0.46, 0.03]), "Time [s]", 0, 86400, valinit=state["t"], valstep=60)
    sl.on_changed(lambda val: (state.update(t=val), redraw()))
    rm = RadioButtons(fig.add_axes([0.58, 0.02, 0.09, 0.17]), ("10", "12.5", "15"), active=("10", "12.5", "15").index(str(mask).rstrip("0").rstrip(".")))
    rm.on_clicked(lambda lab: (state.update(mask=float(lab)), redraw()))
    rl = RadioButtons(fig.add_axes([0.69, 0.02, 0.12, 0.17]), tuple(LOCATIONS), active=list(LOCATIONS).index(location))
    rl.on_clicked(lambda lab: (state.update(loc=lab), redraw()))
    rc = RadioButtons(fig.add_axes([0.83, 0.02, 0.12, 0.17]), tuple(CONSTELLATIONS), active=list(CONSTELLATIONS).index(constellation))
    rc.on_clicked(lambda lab: (state.update(el=build(CONSTELLATIONS[lab]()), cname=lab), redraw()))
    timer = fig.canvas.new_timer(interval=250)
    timer.add_callback(lambda: sl.set_val((sl.val + 60) % 86400))
    btn = Button(fig.add_axes([0.02, 0.07, 0.06, 0.04]), "Play/Pause")
    btn.on_clicked(lambda _e: (timer.stop() if state.update(playing=not state["playing"]) or not state["playing"] else timer.start()))
    redraw(); plt.show()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snapshot"); ap.add_argument("--constellation")
    ap.add_argument("--location", default="Bengaluru", choices=list(LOCATIONS)); ap.add_argument("--mask", type=float, default=10.0)
    ap.add_argument("--time", type=float, default=0.0); ap.add_argument("--config", action="append", default=[], help="constellation JSON file (repeatable)")
    ap.set_defaults(constellation=None)
    a = ap.parse_args(); names = [add_config(c) for c in a.config]
    run(a.snapshot, a.constellation or (names[0] if names else "TRISHELL"), a.location, a.mask, a.time)


if __name__ == "__main__":
    main()
