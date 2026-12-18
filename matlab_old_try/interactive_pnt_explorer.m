function interactive_pnt_explorer()
% INTERACTIVE_PNT_EXPLORER Real-time 3D/Skyplot visual simulator for Baseline-160.
%   Launch directly in MATLAB:
%     >> interactive_pnt_explorer
%
%   Features:
%     - Live 3D Earth & 160-satellite Walker 160/10/4 animation (Play/Pause & Time Slider)
%     - Interactive User Location selector (presets or custom Lat/Lon)
%     - Live Polar Azimuth-Elevation Skyplot with elevation mask ring
%     - Real-time GDOP/PDOP/HDOP/VDOP/TDOP, Nvis, HPE-95%, C/N0, & Doppler readout
%     - Toggleable Orbital Planes & RF ISL Minimum Spanning Tree

    cfg = config_constellation();
    t_vec = 0:30:cfg.sim.duration_sec; % 30 s step for smooth animation (481 frames)
    Nt = numel(t_vec);

    [sat_ecef, ~, vel_ecef, elements] = propagate_j2_constellation( ...
        cfg.baseline.T, cfg.baseline.P, cfg.baseline.F, ...
        cfg.baseline.h_km, cfg.baseline.inc_deg, t_vec, cfg.const);

    isl = analyze_rf_isl(sat_ecef, elements, cfg);

    %% Create Main Interactive Figure
    fig = figure('Name', 'Baseline-200 Interactive Mission Visual Explorer', ...
                 'Color', [0.06 0.08 0.12], 'Position', [40 40 1500 880], ...
                 'NumberTitle', 'off', 'CloseRequestFcn', @on_close);

    %% State Struct Stored in Figure
    state.cfg       = cfg;
    state.t_vec     = t_vec;
    state.Nt        = Nt;
    state.sat_ecef  = sat_ecef;
    state.vel_ecef  = vel_ecef;
    state.elements  = elements;
    state.isl       = isl;
    state.t_idx     = 1;
    state.is_play   = false;
    state.user_lat  = cfg.isl.gs_lat_deg;
    state.user_lon  = cfg.isl.gs_lon_deg;
    state.mask_deg  = cfg.baseline.mask_deg;
    state.show_orbs = true;
    state.show_isl  = false;
    state.auto_rot  = false;

    %% Left Axes: 3D Globe + Constellation + LOS Rays
    ax3d = axes('Parent', fig, 'Position', [0.03 0.16 0.56 0.78], ...
                'Color', [0.03 0.04 0.07], 'XColor', 'w', 'YColor', 'w', 'ZColor', 'w');
    draw_earth_3d(ax3d, cfg.const.Re, true);
    hold(ax3d, 'on');

    P = cfg.baseline.P;
    pcols = lines(P);
    % Static ECEF-approximate plane rings (updated/rotated with Earth angle or ECI-aligned)
    h_orbs = gobjects(P, 1);
    u_ring = linspace(0, 2*pi, 181);
    a = cfg.baseline.a_km;
    inc = elements.inc_rad;
    for p = 1:P
        raan_p = 2*pi*(p-1)/P;
        xr = a*(cos(raan_p)*cos(u_ring) - sin(raan_p)*sin(u_ring)*cos(inc));
        yr = a*(sin(raan_p)*cos(u_ring) + cos(raan_p)*sin(u_ring)*cos(inc));
        zr = a*(sin(u_ring)*sin(inc));
        h_orbs(p) = plot3(ax3d, xr, yr, zr, '-', 'Color', [pcols(p,:) 0.35], 'LineWidth', 1.0);
    end
    state.orb_eci_x = cell(P,1); state.orb_eci_y = cell(P,1); state.orb_eci_z = cell(P,1);
    for p = 1:P
        raan_p = 2*pi*(p-1)/P;
        state.orb_eci_x{p} = a*(cos(raan_p)*cos(u_ring) - sin(raan_p)*sin(u_ring)*cos(inc));
        state.orb_eci_y{p} = a*(sin(raan_p)*cos(u_ring) + cos(raan_p)*sin(u_ring)*cos(inc));
        state.orb_eci_z{p} = a*(sin(u_ring)*sin(inc));
    end

    % Satellite scatter points
    sat_color_mat = pcols(elements.plane_id, :);
    h_sats = scatter3(ax3d, sat_ecef(:,1,1), sat_ecef(:,2,1), sat_ecef(:,3,1), ...
        44, sat_color_mat, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);

    % User marker + LOS rays container
    h_user = scatter3(ax3d, 0, 0, 0, 140, [1 0.85 0.1], '^', 'filled', 'MarkerEdgeColor', 'k');
    h_los  = plot3(ax3d, NaN, NaN, NaN, '-', 'Color', [0.2 1.0 0.55], 'LineWidth', 1.4);
    h_isl_lines = plot3(ax3d, NaN, NaN, NaN, '-', 'Color', [1.0 0.55 0.15], 'LineWidth', 1.3);

    axis(ax3d, 'equal');
    lim = a * 1.15;
    xlim(ax3d, [-lim lim]); ylim(ax3d, [-lim lim]); zlim(ax3d, [-lim lim]);
    view(ax3d, [130 22]);
    grid(ax3d, 'on');
    set(ax3d, 'GridColor', [0.25 0.3 0.4], 'GridAlpha', 0.35);
    camlight(ax3d, 'headlight');
    h_title3d = title(ax3d, 'Baseline-160 Interactive 3D View', 'Color', 'w', 'FontSize', 12, 'FontWeight', 'bold');
    xlabel(ax3d, 'ECEF X [km]'); ylabel(ax3d, 'ECEF Y [km]'); zlabel(ax3d, 'ECEF Z [km]');

    %% Top-Right Axes: Polar Azimuth-Elevation Skyplot
    ax_sky = axes('Parent', fig, 'Position', [0.64 0.50 0.32 0.43], ...
                  'Color', [0.06 0.08 0.12], 'XColor', 'none', 'YColor', 'none');
    hold(ax_sky, 'on');
    axis(ax_sky, 'equal');
    xlim(ax_sky, [-1.15 1.15]); ylim(ax_sky, [-1.15 1.15]);

    % Polar rings (El = 0, 30, 60 deg)
    th_c = linspace(0, 2*pi, 181);
    for el_r = [0, 30, 60]
        rr = (90 - el_r) / 90;
        plot(ax_sky, rr*cos(th_c), rr*sin(th_c), ':', 'Color', [0.4 0.5 0.65], 'LineWidth', 0.8);
        text(ax_sky, 0.03, rr + 0.03, sprintf('%d^{\\circ}', el_r), 'Color', [0.65 0.75 0.85], 'FontSize', 8);
    end
    % Spokes N/E/S/W
    plot(ax_sky, [-1 1], [0 0], ':', 'Color', [0.35 0.45 0.55]);
    plot(ax_sky, [0 0], [-1 1], ':', 'Color', [0.35 0.45 0.55]);
    text(ax_sky, 0,  1.08, 'N (0^{\circ})',  'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    text(ax_sky, 1.09, 0,  'E', 'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    text(ax_sky, 0, -1.09, 'S', 'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    text(ax_sky, -1.09, 0, 'W', 'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');

    % Mask ring handle
    r_m = (90 - state.mask_deg) / 90;
    h_mask_ring = plot(ax_sky, r_m*cos(th_c), r_m*sin(th_c), '--', 'Color', [1.0 0.4 0.3], 'LineWidth', 1.4);
    h_sky_pts   = scatter(ax_sky, NaN, NaN, 75, [0.2 1.0 0.6], 'filled', 'MarkerEdgeColor', 'w');
    h_sky_txt   = gobjects(0);
    h_title_sky = title(ax_sky, 'User Skyplot (Azimuth / Elevation)', 'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');

    %% Bottom-Right Panel: Live Telemetry & PNT Readout
    pnl_info = uipanel('Parent', fig, 'Position', [0.63 0.16 0.34 0.29], ...
                       'BackgroundColor', [0.09 0.12 0.17], 'ForegroundColor', 'w', ...
                       'Title', 'Live PNT Performance Readout', 'FontSize', 10, 'FontWeight', 'bold');
    h_txt_info = uicontrol('Parent', pnl_info, 'Style', 'text', ...
        'Units', 'normalized', 'Position', [0.04 0.05 0.92 0.90], ...
        'BackgroundColor', [0.09 0.12 0.17], 'ForegroundColor', [0.85 0.95 1.0], ...
        'FontName', 'Monospaced', 'FontSize', 10, 'HorizontalAlignment', 'left', ...
        'String', 'Initializing...');

    %% Bottom Control Bar
    pnl_ctrl = uipanel('Parent', fig, 'Position', [0.03 0.02 0.94 0.12], ...
                       'BackgroundColor', [0.10 0.13 0.19], 'ForegroundColor', 'w', ...
                       'Title', 'Simulation & Visualization Controls', 'FontSize', 9.5, 'FontWeight', 'bold');

    h_btn_play = uicontrol('Parent', pnl_ctrl, 'Style', 'pushbutton', ...
        'Units', 'normalized', 'Position', [0.015 0.22 0.08 0.58], ...
        'String', 'Play', 'FontWeight', 'bold', 'FontSize', 10, ...
        'BackgroundColor', [0.18 0.62 0.35], 'ForegroundColor', 'w', ...
        'Callback', @on_play_pause);

    h_slider = uicontrol('Parent', pnl_ctrl, 'Style', 'slider', ...
        'Units', 'normalized', 'Position', [0.11 0.35 0.25 0.32], ...
        'Min', 1, 'Max', Nt, 'Value', 1, 'SliderStep', [1/(Nt-1), 10/(Nt-1)], ...
        'Callback', @on_slider);

    h_lbl_time = uicontrol('Parent', pnl_ctrl, 'Style', 'text', ...
        'Units', 'normalized', 'Position', [0.11 0.05 0.25 0.26], ...
        'BackgroundColor', [0.10 0.13 0.19], 'ForegroundColor', 'w', ...
        'String', 'Time: 0.0 min (Epoch 1)', 'FontSize', 8.5);

    % User location presets
    uicontrol('Parent', pnl_ctrl, 'Style', 'text', 'Units', 'normalized', ...
        'Position', [0.38 0.56 0.11 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', [0.8 0.9 1.0], 'String', 'User Location:', 'HorizontalAlignment', 'left');
    presets = {'Bengaluru (13.0N, 77.6E)', 'New Delhi (28.6N, 77.2E)', ...
               'London (51.5N, -0.1E)', 'Equator (0.0N, 0.0E)', ...
               'Svalbard (78.2N, 15.4E)', 'South Pole (-90.0S, 0.0E)'};
    preset_coords = [13.03 77.57; 28.61 77.21; 51.51 -0.13; 0.0 0.0; 78.22 15.40; -90.0 0.0];
    uicontrol('Parent', pnl_ctrl, 'Style', 'popupmenu', 'Units', 'normalized', ...
        'Position', [0.38 0.16 0.17 0.36], 'String', presets, 'Callback', @on_preset);

    % Custom Lat / Lon
    uicontrol('Parent', pnl_ctrl, 'Style', 'text', 'Units', 'normalized', ...
        'Position', [0.565 0.56 0.05 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', 'w', 'String', 'Lat:');
    h_edit_lat = uicontrol('Parent', pnl_ctrl, 'Style', 'edit', 'Units', 'normalized', ...
        'Position', [0.615 0.54 0.055 0.34], 'String', num2str(state.user_lat), 'Callback', @on_latlon_edit);

    uicontrol('Parent', pnl_ctrl, 'Style', 'text', 'Units', 'normalized', ...
        'Position', [0.565 0.14 0.05 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', 'w', 'String', 'Lon:');
    h_edit_lon = uicontrol('Parent', pnl_ctrl, 'Style', 'edit', 'Units', 'normalized', ...
        'Position', [0.615 0.12 0.055 0.34], 'String', num2str(state.user_lon), 'Callback', @on_latlon_edit);

    % Mask selector
    uicontrol('Parent', pnl_ctrl, 'Style', 'text', 'Units', 'normalized', ...
        'Position', [0.685 0.56 0.09 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', [0.8 0.9 1.0], 'String', 'Elev Mask:');
    uicontrol('Parent', pnl_ctrl, 'Style', 'popupmenu', 'Units', 'normalized', ...
        'Position', [0.685 0.16 0.09 0.36], 'String', {'5 deg', '10 deg', '15 deg'}, ...
        'Value', 1, 'Callback', @on_mask);

    % Layer toggles
    uicontrol('Parent', pnl_ctrl, 'Style', 'checkbox', 'Units', 'normalized', ...
        'Position', [0.79 0.58 0.18 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', 'w', 'String', 'Show Orbital Planes', 'Value', 1, 'Callback', @on_toggle_orbs);
    uicontrol('Parent', pnl_ctrl, 'Style', 'checkbox', 'Units', 'normalized', ...
        'Position', [0.79 0.30 0.18 0.28], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', [1.0 0.7 0.3], 'String', 'Show RF ISL Tree (from GS)', 'Value', 0, 'Callback', @on_toggle_isl);
    uicontrol('Parent', pnl_ctrl, 'Style', 'checkbox', 'Units', 'normalized', ...
        'Position', [0.79 0.03 0.18 0.26], 'BackgroundColor', [0.10 0.13 0.19], ...
        'ForegroundColor', 'w', 'String', 'Auto-Rotate 3D Globe', 'Value', 0, 'Callback', @on_toggle_rot);

    % Animation Timer
    tmr = timer('ExecutionMode', 'fixedRate', 'Period', 0.06, 'TimerFcn', @on_timer_tick);

    % Initial render
    update_display();

    %% Nested Callback Functions
    function update_display()
        if ~isvalid(fig), return; end
        ti = state.t_idx;
        t_sec = state.t_vec(ti);
        pos = state.sat_ecef(:, :, ti);
        vel = state.vel_ecef(:, :, ti);

        % Rotate ECI orbit rings into ECEF frame at current t_sec
        tg = state.cfg.const.we * t_sec;
        cg = cos(tg); sg = sin(tg);
        for p = 1:P
            if state.show_orbs
                xe = state.orb_eci_x{p}; ye = state.orb_eci_y{p}; ze = state.orb_eci_z{p};
                set(h_orbs(p), 'XData', xe*cg + ye*sg, 'YData', -xe*sg + ye*cg, 'ZData', ze, 'Visible', 'on');
            else
                set(h_orbs(p), 'Visible', 'off');
            end
        end

        % Update satellite positions
        set(h_sats, 'XData', pos(:,1), 'YData', pos(:,2), 'ZData', pos(:,3));

        % Update User ECEF & ENU
        lat = state.user_lat; lon = state.user_lon;
        clat = cosd(lat); slat = sind(lat);
        clon = cosd(lon); slon = sind(lon);
        u_up    = [clat*clon, clat*slon, slat];
        u_east  = [-slon, clon, 0];
        u_north = [-slat*clon, -slat*slon, clat];
        p_usr   = state.cfg.const.Re * u_up;
        set(h_user, 'XData', p_usr(1), 'YData', p_usr(2), 'ZData', p_usr(3));

        % Compute LOS & Skyplot geometry
        d = pos - p_usr;
        rng = sqrt(sum(d.^2, 2));
        u_los = d ./ rng;
        los_U = u_los * u_up';
        los_E = u_los * u_east';
        los_N = u_los * u_north';

        el_deg = asind(min(1, max(-1, los_U)));
        az_deg = mod(atan2d(los_E, los_N), 360);
        vis = find(el_deg >= state.mask_deg);
        nv = numel(vis);

        % Update 3D LOS rays
        if nv > 0
            lx = nan(1, 3*nv); ly = nan(1, 3*nv); lz = nan(1, 3*nv);
            for k = 1:nv
                idx = vis(k);
                lx(3*k-2:3*k-1) = [p_usr(1), pos(idx,1)];
                ly(3*k-2:3*k-1) = [p_usr(2), pos(idx,2)];
                lz(3*k-2:3*k-1) = [p_usr(3), pos(idx,3)];
            end
            set(h_los, 'XData', lx, 'YData', ly, 'ZData', lz);
        else
            set(h_los, 'XData', NaN, 'YData', NaN, 'ZData', NaN);
        end

        % Optional RF ISL Tree Overlay (4-link logical edges visible at current time)
        if state.show_isl
            [u_e, v_e] = find(triu(state.isl.adj_4link, 1) > 0);
            r_clr = state.cfg.const.Re + state.cfg.isl.atm_clearance_km;
            ix = []; iy = []; iz = [];
            for e = 1:numel(u_e)
                p1 = pos(u_e(e),:); p2 = pos(v_e(e),:);
                dv = p2 - p1; dd = norm(dv);
                tau = max(0, min(1, -dot(p1, dv)/(dd^2)));
                if norm(p1 + tau*dv) >= r_clr && dd <= state.cfg.isl.max_range_km
                    ix = [ix, p1(1), p2(1), NaN]; %#ok<AGROW>
                    iy = [iy, p1(2), p2(2), NaN]; %#ok<AGROW>
                    iz = [iz, p1(3), p2(3), NaN]; %#ok<AGROW>
                end
            end
            set(h_isl_lines, 'XData', ix, 'YData', iy, 'ZData', iz, 'Visible', 'on');
        else
            set(h_isl_lines, 'Visible', 'off');
        end

        % Update Skyplot
        r_m_now = (90 - state.mask_deg) / 90;
        set(h_mask_ring, 'XData', r_m_now*cos(th_c), 'YData', r_m_now*sin(th_c));
        if ~isempty(h_sky_txt), delete(h_sky_txt(isvalid(h_sky_txt))); end
        h_sky_txt = gobjects(0);
        if nv > 0
            r_sky = (90 - el_deg(vis)) / 90;
            sx = r_sky .* sind(az_deg(vis));
            sy = r_sky .* cosd(az_deg(vis));
            set(h_sky_pts, 'XData', sx, 'YData', sy, 'CData', pcols(state.elements.plane_id(vis), :));
            for k = 1:nv
                sid = vis(k);
                lbl = sprintf('P%d-%d', state.elements.plane_id(sid), state.elements.sat_in_plane(sid));
                h_sky_txt(k) = text(ax_sky, sx(k)+0.03, sy(k)+0.03, lbl, 'Color', 'w', 'FontSize', 7.5);
            end
        else
            set(h_sky_pts, 'XData', NaN, 'YData', NaN);
        end

        % Compute Instantaneous DOP, Accuracy, Link & Doppler
        gdop = NaN; pdop = NaN; hdop = NaN; vdop = NaN; tdop = NaN;
        if nv >= 4
            H = [-los_E(vis), -los_N(vis), -los_U(vis), ones(nv, 1)];
            HtH = H' * H;
            if rcond(HtH) > 1e-10
                Q = inv(HtH);
                hdop = sqrt(max(0, Q(1,1) + Q(2,2)));
                vdop = sqrt(max(0, Q(3,3)));
                pdop = sqrt(max(0, Q(1,1) + Q(2,2) + Q(3,3)));
                tdop = sqrt(max(0, Q(4,4)));
                gdop = sqrt(max(0, trace(Q)));
            end
        end

        uere = state.cfg.pnt.uere_1sigma_m;
        hpe95 = 1.7308 * hdop * uere;
        vpe95 = 1.9600 * vdop * uere;

        if nv > 0
            max_el = max(el_deg(vis));
            min_r  = min(rng(vis));
            lam_L1 = state.cfg.const.c_m_s / state.cfg.pnt.freq_Hz;
            fspl   = 20 * log10(4 * pi * (min_r * 1000.0) / lam_L1);
            cn0    = state.cfg.pnt.tx_eirp_dBW + state.cfg.pnt.rx_gain_dBi ...
                     - fspl - state.cfg.pnt.atm_loss_dB - state.cfg.pnt.impl_loss_dB - state.cfg.pnt.N0_dBW_Hz;
            rr     = sum(u_los(vis,:) .* vel(vis,:), 2);
            max_fd = max(abs(rr) * 1000.0 / lam_L1) / 1000.0;
        else
            max_el = 0; cn0 = NaN; max_fd = NaN;
        end

        info_str = sprintf([ ...
            'Constellation : Walker %d/%d/%d (%.0f km, %.0f deg)\n' ...
            'User Position : Lat %+6.2f deg | Lon %+7.2f deg\n' ...
            'Visible Sats  : %2d  (Mask: %.0f deg | Max El: %.1f deg)\n' ...
            '----------------------------------------------------\n' ...
            'GDOP : %5.2f  |  PDOP : %5.2f  |  TDOP : %5.2f\n' ...
            'HDOP : %5.2f  |  VDOP : %5.2f\n' ...
            'HPE 95%% : %4.2f m   |   VPE 95%% : %4.2f m\n' ...
            'Best L1 C/N0 : %5.1f dB-Hz  |  Max Doppler: %4.1f kHz'], ...
            state.cfg.baseline.T, state.cfg.baseline.P, state.cfg.baseline.F, ...
            state.cfg.baseline.h_km, state.cfg.baseline.inc_deg, ...
            lat, lon, nv, state.mask_deg, max_el, ...
            gdop, pdop, tdop, hdop, vdop, hpe95, vpe95, cn0, max_fd);
        set(h_txt_info, 'String', info_str);

        set(h_lbl_time, 'String', sprintf('Time: %.1f min (Epoch %d/%d)', t_sec/60, ti, state.Nt));
        set(h_title3d, 'String', sprintf('%s Interactive 3D View | t = %.1f min | N_{vis} = %d | PDOP = %.2f', ...
            state.cfg.baseline.short_name, t_sec/60, nv, pdop));
        set(h_title_sky, 'String', sprintf('User Skyplot (N_{vis} = %d, Mask = %.0f^{\\circ})', nv, state.mask_deg));

        if state.auto_rot
            [az_v, el_v] = view(ax3d);
            view(ax3d, [az_v + 0.8, el_v]);
        end
        drawnow limitrate;
    end

    function on_play_pause(src, ~)
        state.is_play = ~state.is_play;
        if state.is_play
            set(src, 'String', 'Pause', 'BackgroundColor', [0.80 0.30 0.25]);
            start(tmr);
        else
            set(src, 'String', 'Play', 'BackgroundColor', [0.18 0.62 0.35]);
            stop(tmr);
        end
    end

    function on_timer_tick(~, ~)
        if ~isvalid(fig), stop(tmr); return; end
        state.t_idx = mod(state.t_idx, state.Nt) + 1;
        set(h_slider, 'Value', state.t_idx);
        update_display();
    end

    function on_slider(src, ~)
        state.t_idx = max(1, min(state.Nt, round(get(src, 'Value'))));
        update_display();
    end

    function on_preset(src, ~)
        idx = get(src, 'Value');
        state.user_lat = preset_coords(idx, 1);
        state.user_lon = preset_coords(idx, 2);
        set(h_edit_lat, 'String', num2str(state.user_lat));
        set(h_edit_lon, 'String', num2str(state.user_lon));
        update_display();
    end

    function on_latlon_edit(~, ~)
        la = str2double(get(h_edit_lat, 'String'));
        lo = str2double(get(h_edit_lon, 'String'));
        if ~isnan(la) && la >= -90 && la <= 90, state.user_lat = la; end
        if ~isnan(lo) && lo >= -180 && lo <= 180, state.user_lon = lo; end
        update_display();
    end

    function on_mask(src, ~)
        masks = [5, 10, 15];
        state.mask_deg = masks(get(src, 'Value'));
        update_display();
    end

    function on_toggle_orbs(src, ~)
        state.show_orbs = logical(get(src, 'Value'));
        update_display();
    end

    function on_toggle_isl(src, ~)
        state.show_isl = logical(get(src, 'Value'));
        update_display();
    end

    function on_toggle_rot(src, ~)
        state.auto_rot = logical(get(src, 'Value'));
    end

    function on_close(~, ~)
        try
            stop(tmr);
            delete(tmr);
        catch
        end
        delete(fig);
    end
end
