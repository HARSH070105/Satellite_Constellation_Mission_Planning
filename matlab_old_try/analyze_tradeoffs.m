function trade = analyze_tradeoffs(cfg)
% ANALYZE_TRADEOFFS Performs orbital altitude sweep & multi-candidate trade-off analysis.
%   Evaluates:
%     1) Altitude design space (550 km to 2000 km):
%        - Single-sat footprint coverage at 10 deg mask
%        - Free-space path loss (L1 1575.42 MHz at 10 deg elevation slant range)
%        - Orbital period & max pass duration
%        - Ballistic natural orbital lifetime estimate (CIRA/Jacchia scale-height model)
%        - Deorbit delta-V to 5-year compliance perigee (450 km)
%        - Inner Van Allen belt proton radiation dose proxy
%     2) Candidate constellation architectures (cfg.candidates):
%        - Global Min/Avg Nvis, 95th-percentile PDOP, Availability (%),
%          Launch plane count, Total satellites, Commercial PNT weighted score.

    Re = cfg.const.Re;
    mu = cfg.const.mu;
    mask_rad = deg2rad(cfg.baseline.mask_deg);
    lambda_L1 = cfg.const.c_m_s / cfg.pnt.freq_Hz;

    %% 1. Altitude Trade Sweep (550 km to 2000 km)
    h_vec = 550:50:2000;
    Na = numel(h_vec);
    alt.h_km          = h_vec;
    alt.T_orb_min     = zeros(1, Na);
    alt.cov_pct       = zeros(1, Na);
    alt.min_sats_4x   = zeros(1, Na);
    alt.fspl_edge_dB  = zeros(1, Na);
    alt.deorbit_dv_ms = zeros(1, Na);
    alt.rad_dose_krad = zeros(1, Na);
    alt.nat_life_yr   = zeros(1, Na);

    % Reference spacecraft ballistic coefficient B = m / (Cd * A) = 50 kg/m^2
    B_kg_m2 = 50.0;

    for idx = 1:Na
        h = h_vec(idx);
        r = Re + h;
        n = sqrt(mu / r^3);
        alt.T_orb_min(idx) = 2 * pi / n / 60.0;

        % Earth central angle lambda for elevation mask
        rho = asin((Re / r) * cos(mask_rad));
        lam = pi / 2 - mask_rad - rho;
        cov_frac = (1 - cos(lam)) / 2.0;
        alt.cov_pct(idx)     = 100.0 * cov_frac;
        alt.min_sats_4x(idx) = 4.0 / cov_frac; % Theoretical lower bound

        % Slant range at 10 deg elevation mask
        d_edge_km = sqrt(r^2 + Re^2 - 2 * r * Re * cos(lam));
        alt.fspl_edge_dB(idx) = 20 * log10(4 * pi * (d_edge_km * 1000.0) / lambda_L1);

        % Hohmann deorbit delta-V from circular h_km to 450 km perigee (<5 yr decay)
        r_p = Re + 450.0;
        v_circ = sqrt(mu / r);
        a_trans = 0.5 * (r + r_p);
        v_trans = sqrt(mu * (2 / r - 1 / a_trans));
        alt.deorbit_dv_ms(idx) = abs(v_circ - v_trans) * 1000.0;

        % Natural orbital lifetime proxy (piecewise exponential atmosphere, moderate solar)
        if h <= 700
            rho_atm = 1e-13 * exp(-(h - 600) / 72.0);
        elseif h <= 1100
            rho_atm = 2.5e-14 * exp(-(h - 700) / 115.0);
        else
            rho_atm = 7.7e-16 * exp(-(h - 1100) / 210.0);
        end
        H_m = (70 + 0.14 * h) * 1000.0;
        v_ms = v_circ * 1000.0;
        da_dt = -rho_atm * (r * 1000.0) * v_ms / B_kg_m2; % ~ -rho * v / B * r
        % Scale-height decay lifetime tau ~ H / |da/dt|
        tau_sec = H_m / max(1e-15, abs(da_dt));
        alt.nat_life_yr(idx) = min(1000.0, tau_sec / (365.25 * 86400));

        % Inner Van Allen Belt TID proxy behind 4 mm Al shielding (7.5 yr mission, krad(Si))
        % Models benign zone <1250 km and steep proton flux rise above 1400-1800 km
        alt.rad_dose_krad(idx) = 6.0 + 4.0 * exp((h - 1000) / 420.0) + ...
                                 160.0 * exp(-((h - 2400) / 520.0).^2);
    end
    trade.alt = alt;

    %% 2. Candidate Constellation Evaluation
    cands = cfg.candidates;
    Nc = size(cands, 1);
    t_eval = 0:180:cfg.sim.duration_sec;

    res_table = struct([]);
    for c = 1:Nc
        name    = cands{c, 1};
        T       = cands{c, 2};
        P       = cands{c, 3};
        F       = cands{c, 4};
        h_km    = cands{c, 5};
        inc_deg = cands{c, 6};

        [s_ecef, ~, v_ecef, ~] = propagate_j2_constellation(T, P, F, h_km, inc_deg, t_eval, cfg.const);
        fom = evaluate_pnt_foms(s_ecef, v_ecef, cfg, cfg.baseline.mask_deg, true);

        rad_krad = interp1(alt.h_km, alt.rad_dose_krad, h_km, 'linear', 'extrap');
        fspl_dB  = interp1(alt.h_km, alt.fspl_edge_dB,  h_km, 'linear', 'extrap');
        dv_ms    = interp1(alt.h_km, alt.deorbit_dv_ms, h_km, 'linear', 'extrap');

        % Commercial PNT Priority Weighted Score (0-100):
        %   1. User Requirements / PNT Accuracy & Availability (40%)
        %   2. Constellation Efficiency (performance per sat/plane) (25%)
        %   3. Launch Deployment Simplicity (fewer planes = lower CAPEX) (20%)
        %   4. Orbital Sustainability & Radiation Lifetime (15%)
        s_avail = max(0, min(100, (fom.Avail_pct - 90.0) * 10.0));
        s_pdop  = max(0, min(100, (4.5 - fom.stats.PDOP.global.p95) / 2.2 * 100.0));
        s_user  = 0.60 * s_avail + 0.40 * s_pdop;

        s_eff   = max(0, min(100, 100.0 * (180.0 / T) * (fom.Avail_pct / 100.0)^6));
        s_lnch  = max(0, min(100, 100.0 - (P - 8) * 7.0 - max(0, T - 140) * 0.14));
        s_sust  = max(0, min(100, 100.0 - max(0, rad_krad - 20.0) * 1.4 - max(0, dv_ms - 180) * 0.25));

        total_score = 0.40 * s_user + 0.25 * s_eff + 0.20 * s_lnch + 0.15 * s_sust;

        res_table(c).name        = name;
        res_table(c).T           = T;
        res_table(c).P           = P;
        res_table(c).F           = F;
        res_table(c).h_km        = h_km;
        res_table(c).inc_deg     = inc_deg;
        res_table(c).min_nvis    = fom.stats.Nvis.global.min;
        res_table(c).avg_nvis    = fom.stats.Nvis.global.mean;
        res_table(c).avg_pdop    = fom.stats.PDOP.global.mean;
        res_table(c).p95_pdop    = fom.stats.PDOP.global.p95;
        res_table(c).avail_pct   = fom.Avail_pct;
        res_table(c).rad_krad    = rad_krad;
        res_table(c).fspl_dB     = fspl_dB;
        res_table(c).deorbit_dv  = dv_ms;
        res_table(c).score_user  = s_user;
        res_table(c).score_eff   = s_eff;
        res_table(c).score_lnch  = s_lnch;
        res_table(c).score_sust  = s_sust;
        res_table(c).total_score = total_score;
    end

    trade.candidates = res_table;

    %% 3. Priority Ranking Weights for Commercial PNT Mission
    trade.priorities = { ...
        '1. User Requirements (Availability, PDOP, C/N0)', 0.40; ...
        '2. Constellation Efficiency (Sats & Geometry/Capex)', 0.25; ...
        '3. Launch Deployment (Planes & Rideshare Fit)',   0.20; ...
        '4. Orbital Sustainability & Radiation Lifetime',  0.15  ...
    };
end
