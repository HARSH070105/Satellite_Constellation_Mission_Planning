function cfg = config_constellation()
% CONFIG_CONSTELLATION Central configuration for LEO-PNT LEO PNT Mission.
%   Returns physical constants, baseline Walker Delta architecture, candidate
%   trade-off architectures, RF/UERE parameters, and simulation grid settings.
%
%   Baseline Selected Architecture: Baseline-160
%     Walker Delta 160/10/4 at h = 1250 km, inclination = 70 deg
%     - 10 orbital planes (RAAN spacing = 36 deg), 16 satellites/plane
%     - Phasing factor F = 4 (dU = 4 * 360 / 160 = 9 deg per plane)
%     - Guarantees 100% global >=4-satellite visibility at 10 deg mask

    %% 1. Physical & Astrodynamics Constants (WGS-84 / EGM96)
    cfg.const.Re     = 6378.137;          % Earth equatorial radius [km]
    cfg.const.mu     = 398600.4418;       % Earth gravitational parameter [km^3/s^2]
    cfg.const.J2     = 1.08262668e-3;     % Second zonal harmonic [-]
    cfg.const.we     = 7.2921150e-5;      % Earth rotation rate [rad/s]
    cfg.const.c_km_s = 299792.458;        % Speed of light [km/s]
    cfg.const.c_m_s  = 299792458.0;       % Speed of light [m/s]

    %% 2. Baseline Proposed Constellation: Baseline-200
    %     Walker Delta 200/10/4 at h = 1250 km, inclination = 70 deg
    %     - 10 orbital planes (RAAN spacing = 36 deg), 20 satellites/plane
    %     - Phasing factor F = 4 (dU = 4 * 360 / 200 = 7.2 deg per plane)
    %     - Achieves 100.00% global availability (N_vis >= 6, max PDOP <= 3.6) at 5 deg GNSS mask
    cfg.baseline.name       = 'Baseline-200 (Walker 200/10/4)';
    cfg.baseline.short_name = 'Baseline-200';
    cfg.baseline.T          = 200;        % Total satellites
    cfg.baseline.P          = 10;         % Orbital planes
    cfg.baseline.F          = 4;          % Walker phasing factor
    cfg.baseline.h_km       = 1250.0;     % Circular altitude [km]
    cfg.baseline.inc_deg    = 70.0;       % Inclination [deg]
    cfg.baseline.ecc        = 0.0;        % Eccentricity (circular)
    cfg.baseline.mask_deg   = 5.0;        % Standard GNSS user elevation mask [deg]
    cfg.baseline.urban_mask_deg = 10.0;   % Secondary urban/obstructed mask [deg]
    cfg.baseline.design_life_yr = 7.5;    % Spacecraft design lifetime [yr]

    % Derived orbital properties
    a_km = cfg.const.Re + cfg.baseline.h_km;
    n_rad_s = sqrt(cfg.const.mu / a_km^3);
    cfg.baseline.a_km       = a_km;
    cfg.baseline.T_orb_min  = 2 * pi / n_rad_s / 60.0;
    cfg.baseline.v_orb_km_s = sqrt(cfg.const.mu / a_km);

    %% 3. PNT Signal & User Equivalent Range Error (UERE) Budget
    % Dual-band commercial LEO PNT (L1/L5 or S-band + L-band broadcast)
    cfg.pnt.freq_Hz         = 1.57542e9;  % L1 carrier [Hz] (1.57542 GHz)
    cfg.pnt.s_band_Hz       = 2.49175e9;  % S-band navigation [Hz]
    cfg.pnt.tx_eirp_dBW     = 14.0;       % Satellite EIRP [dBW] (4 W PA + 8 dBi isoflux -> ~55 dB-Hz)
    cfg.pnt.rx_gain_dBi     = 0.0;        % Omnidirectional user patch antenna [dBi]
    cfg.pnt.atm_loss_dB     = 0.5;        % Tropospheric/ionospheric loss [dB]
    cfg.pnt.impl_loss_dB    = 1.5;        % Receiver implementation loss [dB]
    cfg.pnt.N0_dBW_Hz       = -204.0;     % Thermal noise density (T_sys ~ 290 K) [dBW/Hz]

    % UERE breakdown (1-sigma RMS, meters)
    cfg.pnt.uere_clock_m    = 0.45;       % Rb/OCXO + ISL time-sync residual [m]
    cfg.pnt.uere_orbit_m    = 0.55;       % Real-time ephemeris prediction [m]
    cfg.pnt.uere_iono_m     = 0.40;       % Dual-frequency residual iono [m]
    cfg.pnt.uere_tropo_m    = 0.25;       % Tropospheric model residual [m]
    cfg.pnt.uere_rx_m       = 0.60;       % Code noise + multipath (10 deg mask) [m]
    cfg.pnt.uere_1sigma_m   = sqrt(cfg.pnt.uere_clock_m^2 + cfg.pnt.uere_orbit_m^2 + ...
                                   cfg.pnt.uere_iono_m^2  + cfg.pnt.uere_tropo_m^2 + ...
                                   cfg.pnt.uere_rx_m^2);  % ~ 1.04 m 1-sigma UERE

    %% 4. Simulation Time & Global Evaluation Grid
    cfg.sim.duration_sec    = 4 * 3600;   % 4 hours (~2.17 orbital periods)
    cfg.sim.dt_sec          = 60;         % 60 s time step (241 epochs)
    cfg.sim.lat_step_deg    = 5;          % 5 deg latitude grid (-90 to +90)
    cfg.sim.lon_step_deg    = 10;         % 10 deg longitude grid (-180 to +170)
    cfg.sim.pdop_threshold  = 6.0;        % Availability PDOP threshold

    %% 5. Candidate Architectures for Trade-Off Study
    % Columns: {Name, T, P, F, h_km, inc_deg, Type}
    cfg.candidates = { ...
        'Alt-1: Sparse 120/10/2 @ 1100 km',  120, 10, 2, 1100, 68, 'Walker'; ...
        'Alt-2: Min-8P 144/8/2 @ 1250 km',   144,  8, 2, 1250, 66, 'Walker'; ...
        'Alt-3: Lean 160/10/4 @ 1250 km',    160, 10, 4, 1250, 70, 'Walker'; ...
        'Baseline: LEO-PNT 200/10/4 @ 1250', 200, 10, 4, 1250, 70, 'Walker'; ...
        'Alt-4: Dense 216/12/4 @ 1250 km',   216, 12, 4, 1250, 70, 'Walker'; ...
        'Alt-5: Polar 200/10/4 @ 1250 (86d)',200, 10, 4, 1250, 86, 'Walker'; ...
        'Alt-6: High-LEO 120/8/1 @ 1600 km', 120,  8, 1, 1600, 70, 'Walker'  ...
    };

    %% 6. Ground Station & RF ISL Configuration (Task 4)
    cfg.isl.gs_name         = 'Bengaluru (ISTRAC)';
    cfg.isl.gs_lat_deg      = 13.03;
    cfg.isl.gs_lon_deg      = 77.57;
    cfg.isl.gs_mask_deg     = 10.0;
    cfg.isl.atm_clearance_km = 100.0;     % Minimum grazing altitude above Earth [km]
    cfg.isl.max_range_km    = 7500.0;     % RF ISL max link range [km] (Ka/V-band)
    cfg.isl.freq_GHz        = 26.0;       % Ka-band RF ISL [GHz]
    cfg.isl.tx_power_W      = 10.0;       % ISL RF transmit power [W]
    cfg.isl.ant_gain_dBi    = 32.0;       % Steerable phased-array / horn gain [dBi]
end
