# Baseline-200: MATLAB LEO PNT Constellation & Visual Explorer

Pure-MATLAB (zero extra toolboxes required) simulation, trade-off analysis, RF ISL connectivity solver, and visual exploration suite for the **Baseline-200** Commercial LEO PNT Mission (`Walker Delta 200/10/4` at `h = 1250 km`, `i = 70°`).

## Quick Start in MATLAB

1. Open MATLAB and `cd` into the `matlab` folder:
   ```matlab
   cd('/Users/harsh/Desktop/Vyomic/Mission_Planning_PS/matlab')
   ```
2. **Generate all 5 engineering visual dashboards & export 300-DPI PNGs** (plus full Command Window FoM, Trade-Off, and ISL summary tables):
   ```matlab
   run_all_visuals
   ```
   Exported figures are saved to `matlab/figures/`:
   - `01_constellation_3d_groundtracks.png` — 3D globe + 10 orbital planes + 160 satellites + GS LOS rays + 2D ground tracks & footprints
   - `02_global_fom_heatmaps.png` — Global maps of mean/min visible satellites, mean PDOP, and 95% Horizontal Positioning Error (`HPE_95`)
   - `03_fom_statistical_bounds.png` — Average, Min, Max, and 95th Percentile across Latitude, Longitude, and Time + global DOP CDFs
   - `04_tradeoff_dashboard.png` — 550–2000 km altitude trade curves, 7-candidate Pareto plot, & commercial priority weighted scores
   - `05_rf_isl_spanning_tree.png` — Task 4: 3D BFS minimum-link RF ISL spanning tree from 1 Ground Station (`199 ISLs + 1 GS uplink`), 2D logical hop map, & hop distribution

3. **Launch the Live Interactive 3D & Skyplot Visual Simulator**:
   ```matlab
   interactive_pnt_explorer
   ```
   - **Play / Pause** real-time orbital motion or scrub the **Time Slider**
   - Switch **User Location** presets (`Bengaluru`, `New Delhi`, `London`, `Equator`, `Svalbard`, `South Pole`) or enter custom Lat/Lon
   - Change **Elevation Mask** (`5°`, `10°`, `15°`)
   - Toggle **Orbital Planes**, **RF ISL Spanning Tree**, and **Auto-Rotate Globe**
   - Inspect the live **Polar Azimuth–Elevation Skyplot** and real-time **GDOP/PDOP/HDOP/VDOP/TDOP, HPE-95%, C/N0, and Doppler** telemetry.

## File Inventory

| File | Purpose |
| :--- | :--- |
| `config_constellation.m` | Central parameters: constants, `Baseline-160` baseline, signal/UERE budget, 7 trade-off candidates, & GS/ISL config |
| `propagate_j2_constellation.m` | Vectorized $J_2$-perturbed Keplerian propagator (ECI & ECEF positions + Doppler velocity) |
| `evaluate_pnt_foms.m` | Computes `N_vis`, exact ENU `GDOP/PDOP/HDOP/VDOP/TDOP`, `C/N0`, Doppler, `HPE_95/VPE_95`, & Time/Lat/Lon statistics |
| `analyze_tradeoffs.m` | Sweeps 550–2000 km altitude (footprint, FSPL, Van Allen TID, drag lifetime, deorbit $\Delta V$) & scores 7 candidates |
| `analyze_rf_isl.m` | Evaluates Earth-limb LOS, BFS minimum-link spanning tree from 1 GS, hop depth, & 26 GHz Ka-band ISL margin |
| `draw_earth_3d.m` | 3D Earth renderer with built-in `topo.mat` texture & lat/lon graticule fallback |
| `plot_3d_constellation.m` | 3D constellation geometry + 2D ground track & coverage footprint visualizer |
| `plot_global_heatmaps.m` | 2x2 global spatial heatmaps of $N_{\text{vis}}$, min $N_{\text{vis}}$, PDOP, and `HPE_95` |
| `plot_fom_statistics.m` | Statistical envelope & CDF plots decomposed by Latitude, Longitude, and Time |
| `plot_tradeoff_dashboard.m` | Altitude trade curves, Pareto front, & commercial PNT weighted score chart |
| `plot_isl_network.m` | 3D & 2D logical RF ISL spanning tree and hop histogram visualizer |
| `interactive_pnt_explorer.m` | Real-time interactive 3D Earth + Polar Skyplot + PNT telemetry GUI |
| `run_all_visuals.m` | One-click master script running all analyses and exporting all 5 figures |
