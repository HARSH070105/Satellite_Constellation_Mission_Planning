function fom = evaluate_pnt_foms(sat_ecef, vel_ecef, cfg, mask_deg, fast_mode)
% EVALUATE_PNT_FOMS Evaluates critical PNT Figures of Merit across global Lat x Lon x Time.
%   fom = evaluate_pnt_foms(sat_ecef, vel_ecef, cfg, mask_deg, fast_mode)
%
%   Computes:
%     - Visible satellite count (N_vis)
%     - GDOP, PDOP, HDOP, VDOP, TDOP via exact ENU design matrix H
%     - Navigation availability (N_vis >= 4 & PDOP <= threshold)
%     - Max elevation angle [deg] & min slant range [km]
%     - Received L1 C/N0 [dB-Hz] & max absolute Doppler shift [kHz]
%     - 95% Horizontal & Vertical Positioning Error (HPE, VPE) [m]
%     - Statistical summaries (Mean, Min, Max, P95, P05) across Time, Latitude, Longitude

    if nargin < 4 || isempty(mask_deg)
        mask_deg = cfg.baseline.mask_deg;
    end
    if nargin < 5
        fast_mode = false;
    end

    Re = cfg.const.Re;
    sin_mask = sind(mask_deg);

    if fast_mode
        lat_vec = -85:10:85;
        lon_vec = -180:20:160;
    else
        lat_vec = -90:cfg.sim.lat_step_deg:90;
        lon_vec = -180:cfg.sim.lon_step_deg:(180 - cfg.sim.lon_step_deg);
    end

    Nlat = numel(lat_vec);
    Nlon = numel(lon_vec);
    Npts = Nlat * Nlon;
    Nt   = size(sat_ecef, 3);
    Nsat = size(sat_ecef, 1);

    [LON_G, LAT_G] = meshgrid(lon_vec, lat_vec);
    lat_flat = LAT_G(:);
    lon_flat = LON_G(:);

    % User positions in ECEF [Npts x 3] and local ENU unit basis vectors
    clat = cosd(lat_flat); slat = sind(lat_flat);
    clon = cosd(lon_flat); slon = sind(lon_flat);

    U_up    = [clat .* clon, clat .* slon, slat];              % [Npts x 3]
    U_east  = [-slon,         clon,        zeros(Npts, 1)];    % [Npts x 3]
    U_north = [-slat .* clon, -slat .* slon, clat];            % [Npts x 3]
    P_usr   = Re * U_up;                                       % [Npts x 3]

    % Preallocate [Npts x Nt] tensors
    Nvis_mat    = zeros(Npts, Nt);
    GDOP_mat    = nan(Npts, Nt);
    PDOP_mat    = nan(Npts, Nt);
    HDOP_mat    = nan(Npts, Nt);
    VDOP_mat    = nan(Npts, Nt);
    TDOP_mat    = nan(Npts, Nt);
    MaxEl_mat   = nan(Npts, Nt);
    MinRng_mat  = nan(Npts, Nt);
    CN0_mat     = nan(Npts, Nt);
    MaxDopp_mat = nan(Npts, Nt);

    lambda_L1 = cfg.const.c_m_s / cfg.pnt.freq_Hz;

    for t_idx = 1:Nt
        S = sat_ecef(:, :, t_idx);   % [Nsat x 3]
        V = vel_ecef(:, :, t_idx);   % [Nsat x 3]

        % Vectorized user-to-sat LOS: [Npts x Nsat] per component
        dx = S(:, 1)' - P_usr(:, 1);
        dy = S(:, 2)' - P_usr(:, 2);
        dz = S(:, 3)' - P_usr(:, 3);
        rng = sqrt(dx.^2 + dy.^2 + dz.^2);

        % Unit LOS in ECEF
        ux = dx ./ rng;
        uy = dy ./ rng;
        uz = dz ./ rng;

        % Project onto local ENU axes [Npts x Nsat]
        los_U = ux .* U_up(:, 1)    + uy .* U_up(:, 2)    + uz .* U_up(:, 3);
        los_E = ux .* U_east(:, 1)  + uy .* U_east(:, 2)  + uz .* U_east(:, 3);
        los_N = ux .* U_north(:, 1) + uy .* U_north(:, 2) + uz .* U_north(:, 3);

        vis_mask = (los_U >= sin_mask);
        nvis_t = sum(vis_mask, 2);
        Nvis_mat(:, t_idx) = nvis_t;

        % Relative velocity projection for Doppler (km/s -> m/s)
        rr_kms = ux .* V(:, 1)' + uy .* V(:, 2)' + uz .* V(:, 3)';

        for p_idx = 1:Npts
            vm = vis_mask(p_idx, :);
            nv = nvis_t(p_idx);
            if nv == 0
                continue;
            end

            el_vis = asind(min(1.0, max(-1.0, los_U(p_idx, vm))));
            rng_vis = rng(p_idx, vm);
            MaxEl_mat(p_idx, t_idx)  = max(el_vis);
            min_r = min(rng_vis);
            MinRng_mat(p_idx, t_idx) = min_r;

            % Best-satellite L1 C/N0 (dB-Hz) using FSPL at min slant range
            fspl_dB = 20 * log10(4 * pi * (min_r * 1000.0) / lambda_L1);
            CN0_mat(p_idx, t_idx) = cfg.pnt.tx_eirp_dBW + cfg.pnt.rx_gain_dBi ...
                - fspl_dB - cfg.pnt.atm_loss_dB - cfg.pnt.impl_loss_dB - cfg.pnt.N0_dBW_Hz;

            % Max Doppler magnitude across visible satellites [kHz]
            MaxDopp_mat(p_idx, t_idx) = max(abs(rr_kms(p_idx, vm)) * 1000.0 / lambda_L1) / 1000.0;

            if nv >= 4
                H = [-los_E(p_idx, vm)', -los_N(p_idx, vm)', -los_U(p_idx, vm)', ones(nv, 1)];
                HtH = H' * H;
                if rcond(HtH) > 1e-10
                    Q = inv(HtH);
                    q_ee = max(0, Q(1,1));
                    q_nn = max(0, Q(2,2));
                    q_uu = max(0, Q(3,3));
                    q_tt = max(0, Q(4,4));
                    HDOP_mat(p_idx, t_idx) = sqrt(q_ee + q_nn);
                    VDOP_mat(p_idx, t_idx) = sqrt(q_uu);
                    PDOP_mat(p_idx, t_idx) = sqrt(q_ee + q_nn + q_uu);
                    TDOP_mat(p_idx, t_idx) = sqrt(q_tt);
                    GDOP_mat(p_idx, t_idx) = sqrt(q_ee + q_nn + q_uu + q_tt);
                end
            end
        end
    end

    % Reshape back to [Nlat x Nlon x Nt]
    to3d = @(M) reshape(M, [Nlat, Nlon, Nt]);
    fom.lat_vec     = lat_vec;
    fom.lon_vec     = lon_vec;
    fom.mask_deg    = mask_deg;
    fom.Nvis        = to3d(Nvis_mat);
    fom.GDOP        = to3d(GDOP_mat);
    fom.PDOP        = to3d(PDOP_mat);
    fom.HDOP        = to3d(HDOP_mat);
    fom.VDOP        = to3d(VDOP_mat);
    fom.TDOP        = to3d(TDOP_mat);
    fom.MaxEl       = to3d(MaxEl_mat);
    fom.MinRng      = to3d(MinRng_mat);
    fom.CN0         = to3d(CN0_mat);
    fom.MaxDoppler  = to3d(MaxDopp_mat);

    % 3D / Horizontal / Vertical 1-sigma & 95% Accuracy [m]
    uere = cfg.pnt.uere_1sigma_m;
    fom.HPE_95      = 1.7308 * fom.HDOP * uere;  % 2D circular 95% (Rayleigh/Chi2 ~ 1.7308 for HDOP*UERE)
    fom.VPE_95      = 1.9600 * fom.VDOP * uere;  % 1D vertical 95%
    fom.Pos3D_1sig  = fom.PDOP * uere;

    % Navigation Availability: Nvis >= 4 AND PDOP <= threshold
    avail_3d = (fom.Nvis >= 4) & ~isnan(fom.PDOP) & (fom.PDOP <= cfg.sim.pdop_threshold);
    fom.Avail_3D    = avail_3d;
    fom.Avail_pct   = 100.0 * mean(avail_3d(:));

    %% Statistical Decomposition across Time, Latitude, and Longitude
    fom.stats.Nvis  = compute_dim_stats(fom.Nvis,  lat_vec);
    fom.stats.GDOP  = compute_dim_stats(fom.GDOP,  lat_vec);
    fom.stats.PDOP  = compute_dim_stats(fom.PDOP,  lat_vec);
    fom.stats.HDOP  = compute_dim_stats(fom.HDOP,  lat_vec);
    fom.stats.VDOP  = compute_dim_stats(fom.VDOP,  lat_vec);
    fom.stats.TDOP  = compute_dim_stats(fom.TDOP,  lat_vec);
    fom.stats.CN0   = compute_dim_stats(fom.CN0,   lat_vec);
    fom.stats.HPE95 = compute_dim_stats(fom.HPE_95, lat_vec);
    fom.stats.VPE95 = compute_dim_stats(fom.VPE_95, lat_vec);
end

function st = compute_dim_stats(X, lat_vec)
% Computes global & decomposed (Time, Latitude, Longitude) Avg, Min, Max, P95, P05.
    valid = X(~isnan(X));
    if isempty(valid)
        st.global = struct('mean',NaN,'min',NaN,'max',NaN,'p95',NaN,'p05',NaN);
    else
        st.global.mean = mean(valid);
        st.global.min  = min(valid);
        st.global.max  = max(valid);
        st.global.p95  = prctile_local(valid, 95);
        st.global.p05  = prctile_local(valid, 5);
    end

    % Across Time (dim 3) -> [Nlat x Nlon] spatial maps
    st.time_mean = mean(X, 3, 'omitnan');
    st.time_min  = min(X, [], 3, 'omitnan');
    st.time_max  = max(X, [], 3, 'omitnan');
    st.time_p95  = prctile_3d(X, 95, 3);

    % Across Longitude & Time -> [Nlat x 1] Latitude Band profiles
    [Nlat, Nlon, Nt] = size(X);
    X_lat = reshape(X, [Nlat, Nlon * Nt]);
    st.lat_mean = mean(X_lat, 2, 'omitnan');
    st.lat_min  = min(X_lat, [], 2, 'omitnan');
    st.lat_max  = max(X_lat, [], 2, 'omitnan');
    st.lat_p95  = zeros(Nlat, 1);
    st.lat_p05  = zeros(Nlat, 1);
    for i = 1:Nlat
        row = X_lat(i, ~isnan(X_lat(i, :)));
        if isempty(row)
            st.lat_p95(i) = NaN; st.lat_p05(i) = NaN;
        else
            st.lat_p95(i) = prctile_local(row, 95);
            st.lat_p05(i) = prctile_local(row, 5);
        end
    end

    % Regional Latitude Bands: Equatorial (|lat|<=20), Mid (20<|lat|<=60), Polar (|lat|>60)
    eq_idx  = abs(lat_vec) <= 20;
    mid_idx = abs(lat_vec) > 20 & abs(lat_vec) <= 60;
    pol_idx = abs(lat_vec) > 60;
    st.band_eq  = band_summary(X(eq_idx, :, :));
    st.band_mid = band_summary(X(mid_idx, :, :));
    st.band_pol = band_summary(X(pol_idx, :, :));

    % Across Latitude & Time -> [1 x Nlon] Longitude profiles
    X_lon = reshape(permute(X, [2 1 3]), [Nlon, Nlat * Nt]);
    st.lon_mean = mean(X_lon, 2, 'omitnan')';
    st.lon_min  = min(X_lon, [], 2, 'omitnan')';
    st.lon_max  = max(X_lon, [], 2, 'omitnan')';
    st.lon_p95  = zeros(1, Nlon);
    for j = 1:Nlon
        row = X_lon(j, ~isnan(X_lon(j, :)));
        if isempty(row)
            st.lon_p95(j) = NaN;
        else
            st.lon_p95(j) = prctile_local(row, 95);
        end
    end
end

function b = band_summary(sub)
    v = sub(~isnan(sub));
    if isempty(v)
        b = struct('mean',NaN,'min',NaN,'max',NaN,'p95',NaN,'p05',NaN);
    else
        b.mean = mean(v);
        b.min  = min(v);
        b.max  = max(v);
        b.p95  = prctile_local(v, 95);
        b.p05  = prctile_local(v, 5);
    end
end

function p = prctile_local(v, q)
% Toolbox-free percentile computation (no Statistics Toolbox required)
    vs = sort(v(:));
    n = numel(vs);
    if n == 1
        p = vs(1);
        return;
    end
    pos = 1 + (n - 1) * (q / 100.0);
    lo = floor(pos);
    hi = ceil(pos);
    frac = pos - lo;
    p = vs(lo) * (1 - frac) + vs(hi) * frac;
end

function P = prctile_3d(X, q, dim)
    if dim ~= 3
        error('Only dim=3 supported');
    end
    [n1, n2, ~] = size(X);
    P = nan(n1, n2);
    for i = 1:n1
        for j = 1:n2
            v = squeeze(X(i, j, :));
            v = v(~isnan(v));
            if ~isempty(v)
                P(i, j) = prctile_local(v, q);
            end
        end
    end
end
