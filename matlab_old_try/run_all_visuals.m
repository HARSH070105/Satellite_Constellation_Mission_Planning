%% RUN_ALL_VISUALS Master Simulation, Trade-Off, FoM, ISL, & Visualization Suite
%  Mission Planning Engineer PSR - Commercial LEO PNT Constellation (Baseline-160)
%
%  Run this script in MATLAB to:
%    1. Propagate the J2-perturbed Walker 160/10/4 constellation (1250 km, 70 deg)
%    2. Evaluate all critical PNT Figures of Merit (Visibility, GDOP/PDOP/HDOP/VDOP/TDOP,
%       Availability, C/N0, Doppler, HPE95/VPE95) across Time, Latitude, & Longitude
%    3. Run the 550-2000 km altitude trade sweep & 7-architecture trade-off matrix
%    4. Analyze RF ISL connectivity & minimum links from 1 Ground Station (Task 4)
%    5. Generate all 5 visual figures and export 300-DPI PNGs to matlab/figures/
%    6. Optionally open the Interactive 3D / Skyplot Visual Explorer

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(script_dir);
fig_dir = fullfile(script_dir, 'figures');
if ~exist(fig_dir, 'dir')
    mkdir(fig_dir);
end

fprintf('======================================================================\n');
fprintf('  Baseline-200 | Commercial LEO PNT Mission Planning & Visualization\n');
fprintf('======================================================================\n');

%% 1. Load Configuration & Propagate Baseline Constellation
cfg = config_constellation();
t_vec = 0:cfg.sim.dt_sec:cfg.sim.duration_sec;

fprintf('[1/5] Propagating %s (dt=%ds, T=%.1fh)...\n', ...
    cfg.baseline.name, cfg.sim.dt_sec, cfg.sim.duration_sec/3600);
[sat_ecef, sat_eci, vel_ecef, elements] = propagate_j2_constellation( ...
    cfg.baseline.T, cfg.baseline.P, cfg.baseline.F, ...
    cfg.baseline.h_km, cfg.baseline.inc_deg, t_vec, cfg.const);

fprintf('      Orbital Period = %.2f min | Speed = %.3f km/s | J2 RAAN Drift = %.3f deg/day\n', ...
    cfg.baseline.T_orb_min, cfg.baseline.v_orb_km_s, rad2deg(elements.raan_dot)*86400);

%% 2. Evaluate Global PNT Figures of Merit (FoMs)
fprintf('[2/5] Evaluating global PNT Figures of Merit (5x10 deg grid, %d epochs)...\n', numel(t_vec));
fom = evaluate_pnt_foms(sat_ecef, vel_ecef, cfg, cfg.baseline.mask_deg, false);

fprintf('\n--- GLOBAL PNT FIGURES OF MERIT SUMMARY (Mask = %.0f deg, UERE = %.2f m) ---\n', ...
    fom.mask_deg, cfg.pnt.uere_1sigma_m);
fprintf('  Global Availability (N_vis>=4 & PDOP<=6) : %.4f %%\n', fom.Avail_pct);
fprintf('  %-12s | %8s | %8s | %8s | %8s | %8s\n', 'FoM', 'Average', 'Min', 'Max', '95th Pct', '5th Pct');
fprintf('  -------------+----------+----------+----------+----------+----------\n');
print_fom_row('N_vis [-]',   fom.stats.Nvis.global);
print_fom_row('GDOP [-]',    fom.stats.GDOP.global);
print_fom_row('PDOP [-]',    fom.stats.PDOP.global);
print_fom_row('HDOP [-]',    fom.stats.HDOP.global);
print_fom_row('VDOP [-]',    fom.stats.VDOP.global);
print_fom_row('TDOP [-]',    fom.stats.TDOP.global);
print_fom_row('HPE_95 [m]',  fom.stats.HPE95.global);
print_fom_row('VPE_95 [m]',  fom.stats.VPE95.global);
print_fom_row('C/N0 [dBHz]', fom.stats.CN0.global);

fprintf('\n--- PDOP BY LATITUDE BAND ---\n');
fprintf('  Equatorial (|lat|<=20)   : Avg=%.2f | Min=%.2f | P95=%.2f | Max=%.2f\n', ...
    fom.stats.PDOP.band_eq.mean, fom.stats.PDOP.band_eq.min, fom.stats.PDOP.band_eq.p95, fom.stats.PDOP.band_eq.max);
fprintf('  Mid-Lat (20<|lat|<=60)   : Avg=%.2f | Min=%.2f | P95=%.2f | Max=%.2f\n', ...
    fom.stats.PDOP.band_mid.mean, fom.stats.PDOP.band_mid.min, fom.stats.PDOP.band_mid.p95, fom.stats.PDOP.band_mid.max);
fprintf('  Polar (|lat|>60)         : Avg=%.2f | Min=%.2f | P95=%.2f | Max=%.2f\n', ...
    fom.stats.PDOP.band_pol.mean, fom.stats.PDOP.band_pol.min, fom.stats.PDOP.band_pol.p95, fom.stats.PDOP.band_pol.max);

%% 3. Run Architecture & Altitude Trade-Off Study
fprintf('\n[3/5] Running architecture & altitude trade-off study (%d candidates)...\n', ...
    size(cfg.candidates, 1));
trade = analyze_tradeoffs(cfg);

fprintf('\n--- CANDIDATE ARCHITECTURE TRADE-OFF MATRIX ---\n');
fprintf('  %-34s | %4s | %3s | %4s | %6s | %6s | %7s | %5s\n', ...
    'Architecture', 'T', 'P', 'MinV', 'AvgPD', 'P95PD', 'Avail%', 'Score');
fprintf('  -----------------------------------+------+-----+------+--------+--------+---------+------\n');
for c = 1:numel(trade.candidates)
    r = trade.candidates(c);
    fprintf('  %-34s | %4d | %3d | %4d | %6.2f | %6.2f | %6.2f%% | %5.1f\n', ...
        r.name, r.T, r.P, r.min_nvis, r.avg_pdop, r.p95_pdop, r.avail_pct, r.total_score);
end

%% 4. Analyze RF ISL Connectivity from 1 Ground Station (Task 4)
fprintf('\n[4/5] Analyzing RF ISL topology from 1 Ground Station (%s)...\n', cfg.isl.gs_name);
isl = analyze_rf_isl(sat_ecef, elements, cfg);

fprintf('\n--- TASK 4: RF ISL CONNECTIVITY FROM 1 GROUND STATION ---\n');
fprintf('  Ground Station             : %s (%.2f N, %.2f E)\n', cfg.isl.gs_name, cfg.isl.gs_lat_deg, cfg.isl.gs_lon_deg);
fprintf('  GS Simultaneous Visibility : Mean=%.1f sats (Min=%d, Max=%d)\n', isl.gs_vis_mean, isl.gs_vis_min, isl.gs_vis_max);
fprintf('  Minimum Links (1-Beam GS)  : 1 GS Uplink + %d ISLs = %d Total Links (Spanning Tree)\n', ...
    isl.min_isls_1beam, isl.min_total_links);
fprintf('  Minimum ISLs (k-Beam GS)   : %d ISLs (with mean k=%.0f GS uplinks)\n', ...
    isl.min_isls_kbeam_mean, isl.gs_vis_mean);
fprintf('  4-Link Mesh LOS Availability: %.1f%% (Intra=%.0f km, Max Inter=%.0f km)\n', ...
    mean(isl.active_4link_pct), mean(isl.intra_dist_km), isl.max_inter_km);
fprintf('  BFS Hop Depth (1-Beam GS)  : Max=%d hops | Mean=%.2f hops\n', ...
    max(isl.snap_hops), mean(isl.snap_hops));
fprintf('  26 GHz Ka-Band ISL C/N0    : %.1f dB-Hz (worst-case inter-plane range)\n', isl.cn0_isl_dBHz);

%% 5. Generate & Export All Visual Dashboards
fprintf('\n[5/5] Generating and exporting visual figures to %s ...\n', fig_dir);

fig1 = plot_3d_constellation(sat_ecef, sat_eci, elements, cfg, isl);
exportgraphics(fig1, fullfile(fig_dir, '01_constellation_3d_groundtracks.png'), 'Resolution', 250);

fig2 = plot_global_heatmaps(fom, cfg);
exportgraphics(fig2, fullfile(fig_dir, '02_global_fom_heatmaps.png'), 'Resolution', 250);

fig3 = plot_fom_statistics(fom, t_vec, cfg);
exportgraphics(fig3, fullfile(fig_dir, '03_fom_statistical_bounds.png'), 'Resolution', 250);

fig4 = plot_tradeoff_dashboard(trade, cfg);
exportgraphics(fig4, fullfile(fig_dir, '04_tradeoff_dashboard.png'), 'Resolution', 250);

fig5 = plot_isl_network(sat_ecef, isl, cfg);
exportgraphics(fig5, fullfile(fig_dir, '05_rf_isl_spanning_tree.png'), 'Resolution', 250);

fprintf('\nDone! All 5 figures generated and saved.\n');
fprintf('Tip: Run >> interactive_pnt_explorer   to launch the live animated 3D & Skyplot GUI!\n');

function print_fom_row(label, st)
    fprintf('  %-12s | %8.3f | %8.3f | %8.3f | %8.3f | %8.3f\n', ...
        label, st.mean, st.min, st.max, st.p95, st.p05);
end
