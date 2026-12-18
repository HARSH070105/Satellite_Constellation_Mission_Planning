# Review of the original simulation (`matlab_old_try/`)

The original Baseline-200 MATLAB code was **run unmodified** (MATLAB R2026b) and then re-implemented/ported
(`matlab/`, `python/`). Numbers below are measured, not estimated.

## Findings (ordered by impact)

| # | Finding | Evidence | Fix in this repo |
|---|---|---|---|
| 1 | The headline claim "100 % availability, Baseline-200" only holds at the **5° mask**. At the 10–15° masks the project now targets it degrades sharply. | Original code, 200/10/4 @1250 km, 24 h: mask 5° → 100.0 % avail (min N=6); **10° → 98.0 %** (min N=4, P95 PDOP 5.3); **15° → 74.0 %** (min N=3, P95 PDOP 31.9). | Design re-done for 10–15° masks; availability reported at both. |
| 2 | Lat/lon grid is **not area-weighted** and duplicates the poles (the ±90° rows hold 36 identical points each). | Unweighted mean N_vis 10.45 @10° vs 9.05 area-weighted for the same constellation (~15 % over-statement). | Equal-area grid (`vp_grid`, `equal_area_grid`) + area-weighted statistics everywhere. |
| 3 | Only **4 h** simulated (and a 10°×20° grid in "fast mode"). Non-repeating geometry needs a full day; SSO vs inclined planes also drift apart over the year. | — | 24 h at 3-min epochs; 1-year RAAN-drift robustness scan (`analyze_epochs.py`). |
| 4 | **Deorbit claim is wrong**: "450 km perigee ⇒ < 5 yr decay". | Orbit-averaged drag integration: 450×1250 km needs **23.6 yr**; 5-yr compliance needs ≈ 350 km perigee (≈ 230 m/s at 1250 km). | `vp_disposal` / `vpnt.deorbit`, with perigee solved per lifetime target and graveyard / low-thrust alternatives. |
| 5 | Radiation "TID proxy" and the **weighted trade-off scores** are hand-made functions, not physical models. | `analyze_tradeoffs.m` (`rad_dose_krad`, `s_user…s_sust` weights). | Removed. Trade axes are now simulation outputs (coverage, DOP, Doppler, ΔV). Radiation still needs SPENVIS / AE9-AP9 (listed as future work). |
| 6 | DOP statistics are dominated by near-singular geometry: **mean PDOP > P95** (70°N–70°S band: mean 5.65 vs P95 5.32; max 30 149). | Old-200 @10°. | Report P95 / availability; never the mean of a heavy-tailed quantity. |
| 7 | The ISL model gives each satellite **4 fixed neighbours** (a cross-plane link needs a terminal on *both* ends) and reports "min links = T", which is trivially true of any spanning tree. | With a correct terminal budget a full 4-fixed grid reaches only **67–94 %** of satellites from one GS (shell isolation + range-limited cross-plane links). | `vp_isl`: 2-fixed / 3-fixed (paired planes) / 3-fixed + 1 temporary / 4-fixed, with hop depth, path delay and reachability. |
| 8 | **No phasing/collision check.** Walker F can put two satellites at the same point. | New LOW shell with F=0 or F=2 has **0 km** separation; F=1 gives 1 883 km. | Pair-wise close-approach scan (`vp_separation`), altitude-stacked shells (≥ 30 km). |
| 9 | Constant satellite EIRP regardless of off-boresight angle; noise density ignores receiver noise figure. | `evaluate_pnt_foms.m` | Left as is (C/N0 is not a driver of the design); listed as an assumption. |
| 10 | HPE₉₅ = 1.7308·HDOP·UERE assumes isotropic horizontal error. | — | Kept, flagged as approximate. |

## What was *right*
* J2 secular rates, ECI→ECEF rotation and the rotating-frame range-rate (Doppler) sign convention.
* ENU design-matrix DOP formulation (re-derived and unit-tested against a canonical geometry).
* Walker phasing formula.
