# MATLAB implementation

Toolbox-free (base MATLAB only: `graph`/`distances`, `pageinv`, `contourc`). Tested on R2026b.

| File | Purpose |
|---|---|
| `run_demo.m` | **one-file entry point**: tests → full FoM report → figures saved to `matlab/figures` → interactive explorer |
| `run_all.m` | complete study (8 sections), regenerates all figures in `../docs/figures` |
| `compare_architectures.m` | TRISHELL vs Vyomic 244 (inclination sweep) vs Xona 258; writes `../docs/results/*.csv` + figure 08 (Vyomic given as 38°/65°; others = sensitivity; also Baseline-200) |
| `isl_comparison.m` | 4 ISL topologies (2-fixed, paired, 3+1, 4-fixed) x 4 constellations; writes `../docs/results/isl_comparison.csv` + figure 14 |
| `tests/run_tests.m` | 25 checks (closed form, model sanity, MATLAB↔Python parity) |
| `src/vp_config.m` | constants + every constellation definition (edit here to try a design) |
| `src/vp_build.m`, `vp_propagate.m` | Walker/SSO multi-shell elements, secular-J2 propagation, ECEF position/velocity |
| `src/vp_grid.m`, `vp_zone.m`, `vp_stats.m`, `vp_weights.m` | equal-area grid, regional masks, area-weighted statistics |
| `src/vp_eval.m` | N_vis, PDOP/HDOP/VDOP/TDOP/GDOP, Doppler & Doppler-rate per point × epoch |
| `src/vp_disposal.m` | orbit-averaged drag lifetime, perigee-lowering / graveyard / spiral ΔV |
| `src/vp_separation.m` | all-pairs close-approach scan (collision safety, Walker-phasing check) |
| `src/vp_isl.m`, `vp_isl_edges.m`, `vp_isl_sched.m` | RF ISL topology study from one GS; single-beam contact/flood timing |
| `src/vp_report.m`, `vp_stations.m` | legacy-style FoM table; tracking-station list |
| `src/vp_spares.m`, `vp_phasing.m` | failure degradation + spare Monte-Carlo; greedy launch ordering |
| `src/vp_explorer.m` | interactive 3D globe + skyplot + DOP/Doppler telemetry (slider, play, mask, location, constellation) |
| `src/vp_figures.m`, `vp_earth.m`, `vp_coast.m` | figures in the project's visual style |

Headless explorer frame: `vp_explorer('Snapshot','frame.png','Constellation',2,'Epoch',200)` (1 TRISHELL, 2 Xona, 3 Vyomic 244, 4 Baseline-200).
