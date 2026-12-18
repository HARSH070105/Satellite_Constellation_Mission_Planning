function fig = plot_3d_constellation(sat_ecef, sat_eci, elements, cfg, isl)
% PLOT_3D_CONSTELLATION Publication-grade 3D & 2D orbit geometry figure.
%   Panel A (Left):  3D Earth + all 10 orbital planes + 160 satellites + sample user LOS cone
%   Panel B (Right): 2D Ground Tracks (first 1 orbit) + Bengaluru GS & User visibility footprints

    Re = cfg.const.Re;
    P  = cfg.baseline.P;
    T  = cfg.baseline.T;
    a  = cfg.baseline.a_km;

    fig = figure('Name', 'Baseline-160 3D Constellation & Ground Tracks', ...
                 'Color', [0.06 0.08 0.12], 'Position', [60 80 1460 660]);

    %% Panel A: 3D Constellation Geometry (ECI snapshot at t = 0)
    ax1 = subplot(1, 2, 1, 'Parent', fig);
    set(ax1, 'Color', [0.04 0.05 0.08], 'XColor', 'w', 'YColor', 'w', 'ZColor', 'w');
    draw_earth_3d(ax1, Re, true);

    plane_colors = lines(P);
    % Plot full orbital rings in ECI
    u_ring = linspace(0, 2*pi, 181);
    inc = elements.inc_rad;
    for p = 1:P
        raan_p = 2 * pi * (p - 1) / P;
        xr = a * (cos(raan_p)*cos(u_ring) - sin(raan_p)*sin(u_ring)*cos(inc));
        yr = a * (sin(raan_p)*cos(u_ring) + cos(raan_p)*sin(u_ring)*cos(inc));
        zr = a * (sin(u_ring)*sin(inc));
        plot3(ax1, xr, yr, zr, '-', 'Color', [plane_colors(p, :) 0.45], 'LineWidth', 1.1);
    end

    % Plot all 160 satellites at t = 0
    S0 = sat_eci(:, :, 1);
    for p = 1:P
        idx_p = (elements.plane_id == p);
        scatter3(ax1, S0(idx_p, 1), S0(idx_p, 2), S0(idx_p, 3), 38, ...
            plane_colors(p, :), 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    end

    % Highlight Ground Station & visible satellites at t=0 (in ECEF aligned with ECI at t=0)
    gs = isl.gs_ecef;
    scatter3(ax1, gs(1), gs(2), gs(3), 120, [1.0 0.85 0.1], '^', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
    text(ax1, gs(1)*1.08, gs(2)*1.08, gs(3)*1.08, ['  ' cfg.isl.gs_name], ...
        'Color', [1.0 0.90 0.25], 'FontWeight', 'bold', 'FontSize', 9);

    % Draw LOS rays from GS to visible satellites at t=0
    gs_up = gs / norm(gs);
    S0_ecef = sat_ecef(:, :, 1);
    d_gs = S0_ecef - gs;
    rng_gs = sqrt(sum(d_gs.^2, 2));
    vis_gs = find((d_gs * gs_up') ./ rng_gs >= sind(cfg.baseline.mask_deg));
    for k = 1:numel(vis_gs)
        sk = S0_ecef(vis_gs(k), :);
        plot3(ax1, [gs(1) sk(1)], [gs(2) sk(2)], [gs(3) sk(3)], '--', ...
            'Color', [0.2 1.0 0.6 0.65], 'LineWidth', 1.1);
    end

    axis(ax1, 'equal');
    lim = a * 1.15;
    xlim(ax1, [-lim lim]); ylim(ax1, [-lim lim]); zlim(ax1, [-lim lim]);
    view(ax1, [132 24]);
    grid(ax1, 'on');
    set(ax1, 'GridColor', [0.25 0.3 0.4], 'GridAlpha', 0.35);
    camlight(ax1, 'headlight');
    title(ax1, sprintf('%s: Walker %d/%d/%d (h = %.0f km, i = %.0f^{\\circ}) | %d LOS to GS', ...
        cfg.baseline.short_name, T, P, cfg.baseline.F, cfg.baseline.h_km, cfg.baseline.inc_deg, numel(vis_gs)), ...
        'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');
    xlabel(ax1, 'X [km]'); ylabel(ax1, 'Y [km]'); zlabel(ax1, 'Z [km]');

    %% Panel B: 2D Ground Track & Coverage Footprints
    ax2 = subplot(1, 2, 2, 'Parent', fig);
    set(ax2, 'Color', [0.06 0.09 0.14], 'XColor', 'w', 'YColor', 'w');
    hold(ax2, 'on');

    % Draw world map background if coastlines.mat is available, else clean grid
    try
        c = load('coastlines.mat');
        plot(ax2, c.coastlon, c.coastlat, '-', 'Color', [0.45 0.55 0.65], 'LineWidth', 0.8);
    catch
        % Draw simple lat/lon grid
    end

    % Plot 1-orbit ground tracks for 3 representative satellites (Planes 1, 4, 8)
    n_track = min(size(sat_ecef, 3), round(cfg.baseline.T_orb_min * 60 / cfg.sim.dt_sec) + 2);
    S_per_P = round(T / P);
    rep_sats = [1, 3*S_per_P + 1, 7*S_per_P + 1];
    rep_cols = [0.35 0.80 1.0; 1.0 0.55 0.25; 0.75 0.55 1.0];
    for r_i = 1:numel(rep_sats)
        sid = rep_sats(r_i);
        xyz = squeeze(sat_ecef(sid, :, 1:n_track))'; % [Nt x 3]
        lon_t = atan2d(xyz(:, 2), xyz(:, 1));
        lat_t = atan2d(xyz(:, 3), hypot(xyz(:, 1), xyz(:, 2)));
        % Break antimeridian wraparounds
        jumps = find(abs(diff(lon_t)) > 180);
        for j = numel(jumps):-1:1
            idx_j = jumps(j);
            lon_t = [lon_t(1:idx_j); NaN; lon_t(idx_j+1:end)];
            lat_t = [lat_t(1:idx_j); NaN; lat_t(idx_j+1:end)];
        end
        plot(ax2, lon_t, lat_t, '-', 'Color', rep_cols(r_i, :), 'LineWidth', 1.4, ...
            'DisplayName', sprintf('Ground Track Plane %d', elements.plane_id(sid)));
    end

    % Plot all 160 sub-satellite points at t = 0
    lon0 = atan2d(S0_ecef(:, 2), S0_ecef(:, 1));
    lat0 = atan2d(S0_ecef(:, 3), hypot(S0_ecef(:, 1), S0_ecef(:, 2)));
    for p = 1:P
        idx_p = (elements.plane_id == p);
        scatter(ax2, lon0(idx_p), lat0(idx_p), 30, plane_colors(p, :), 'filled', ...
            'MarkerEdgeColor', 'w', 'LineWidth', 0.3, 'HandleVisibility', 'off');
    end

    % Draw footprint circle (10 deg elevation mask) for visible satellites over Bengaluru GS
    rho_rad = asin((Re / a) * cosd(cfg.baseline.mask_deg));
    lam_deg = rad2deg(pi/2 - deg2rad(cfg.baseline.mask_deg) - rho_rad);
    for k = 1:min(numel(vis_gs), 4)
        sid = vis_gs(k);
        [fc_lat, fc_lon] = small_circle_geo(lat0(sid), lon0(sid), lam_deg, 72);
        plot(ax2, fc_lon, fc_lat, ':', 'Color', [0.25 1.0 0.65], 'LineWidth', 1.0, ...
            'HandleVisibility', 'off');
    end

    % Ground station marker + 10 deg visibility boundary
    scatter(ax2, cfg.isl.gs_lon_deg, cfg.isl.gs_lat_deg, 110, [1.0 0.85 0.1], '^', ...
        'filled', 'MarkerEdgeColor', 'k', 'DisplayName', cfg.isl.gs_name);
    [gs_clat, gs_clon] = small_circle_geo(cfg.isl.gs_lat_deg, cfg.isl.gs_lon_deg, lam_deg, 90);
    plot(ax2, gs_clon, gs_clat, '--', 'Color', [1.0 0.85 0.1], 'LineWidth', 1.3, ...
        'DisplayName', '10^{\circ} Visibility Horizon');

    xlim(ax2, [-180 180]); ylim(ax2, [-90 90]);
    xticks(ax2, -180:60:180); yticks(ax2, -90:30:90);
    grid(ax2, 'on');
    set(ax2, 'GridColor', [0.3 0.38 0.48], 'GridAlpha', 0.4);
    xlabel(ax2, 'Longitude [deg]'); ylabel(ax2, 'Latitude [deg]');
    title(ax2, sprintf('Sub-Satellite Positions & 1-Orbit Ground Tracks (Footprint Radius = %.1f^{\\circ})', lam_deg), ...
        'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');
    legend(ax2, 'Location', 'south', 'NumColumns', 2, 'FontSize', 8, ...
        'TextColor', 'w', 'Color', [0.08 0.11 0.16], 'EdgeColor', [0.3 0.4 0.5]);
end

function [lat_c, lon_c] = small_circle_geo(lat0, lon0, radius_deg, npts)
    az = linspace(0, 360, npts);
    lat_c = asind(sind(lat0).*cosd(radius_deg) + cosd(lat0).*sind(radius_deg).*cosd(az));
    lon_c = lon0 + atan2d(sind(az).*sind(radius_deg).*cosd(lat0), ...
                          cosd(radius_deg) - sind(lat0).*sind(lat_c));
    lon_c = mod(lon_c + 180, 360) - 180;
    jumps = find(abs(diff(lon_c)) > 180);
    for j = numel(jumps):-1:1
        k = jumps(j);
        lon_c = [lon_c(1:k), NaN, lon_c(k+1:end)];
        lat_c = [lat_c(1:k), NaN, lat_c(k+1:end)];
    end
end
