function fig = plot_isl_network(sat_ecef, isl, cfg)
% PLOT_ISL_NETWORK Visualizes Task 4 (RF ISL connectivity from 1 Ground Station).
%   Panel A (Left):  3D Globe + Ground Station + BFS Minimum-Link Spanning Tree (159 ISLs + 1 GS link)
%   Panel B (Top R): 2D Walker Logical Topology (Plane x Sat Index) colored by Hop Count from GS
%   Panel C (Bot R): Hop Count Distribution & Time-Varying Network Diameter

    fig = figure('Name', 'Baseline-160 RF ISL Spanning Tree (Task 4)', ...
                 'Color', [0.06 0.08 0.12], 'Position', [80 60 1460 760]);

    Re = cfg.const.Re;
    P  = isl.P;
    S  = isl.S;
    T  = isl.T;
    snap = isl.snap_idx;
    pos = sat_ecef(:, :, snap);
    hops = isl.snap_hops;
    finite_hops = hops(isfinite(hops));
    if isempty(finite_hops)
        max_h = 1;
    else
        max_h = max(finite_hops);
    end
    hops_safe = hops;
    hops_safe(~isfinite(hops_safe)) = max_h;

    %% Panel A: 3D Globe with Minimum-Link RF ISL Spanning Tree
    ax1 = subplot(1, 2, 1, 'Parent', fig);
    set(ax1, 'Color', [0.04 0.05 0.08], 'XColor', 'w', 'YColor', 'w', 'ZColor', 'w');
    draw_earth_3d(ax1, Re, true);

    hop_cmap = turbo(max(max_h, 2));

    % Draw light background 4-link mesh edges
    [u_all, v_all] = find(triu(isl.snap_adj_vis, 1) > 0);
    for e = 1:numel(u_all)
        p1 = pos(u_all(e), :);
        p2 = pos(v_all(e), :);
        plot3(ax1, [p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)], '-', ...
            'Color', [0.4 0.5 0.65 0.14], 'LineWidth', 0.5);
    end

    % Draw Minimum-Link Spanning Tree ISLs (T - 1 = 159 links) colored by hop
    edges = isl.snap_tree_edges;
    for e = 1:size(edges, 1)
        u = edges(e, 1);
        v = edges(e, 2);
        p1 = pos(u, :);
        p2 = pos(v, :);
        hc = hop_cmap(min(max_h, max(hops_safe(u), hops_safe(v))), :);
        plot3(ax1, [p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)], '-', ...
            'Color', hc, 'LineWidth', 1.7);
    end

    % Draw GS -> Root Satellite uplink (Hop 1)
    gs = isl.gs_ecef;
    root = isl.snap_gs_sat;
    plot3(ax1, [gs(1) pos(root, 1)], [gs(2) pos(root, 2)], [gs(3) pos(root, 3)], ...
        '-', 'Color', [1.0 0.9 0.1], 'LineWidth', 2.8);

    % Plot satellites colored by hop count
    sat_cols = hop_cmap(hops_safe, :);
    scatter3(ax1, pos(:, 1), pos(:, 2), pos(:, 3), 42, sat_cols, 'filled', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    scatter3(ax1, gs(1), gs(2), gs(3), 140, [1.0 0.88 0.1], '^', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.1);

    axis(ax1, 'equal');
    lim = cfg.baseline.a_km * 1.15;
    xlim(ax1, [-lim lim]); ylim(ax1, [-lim lim]); zlim(ax1, [-lim lim]);
    view(ax1, [145 20]);
    grid(ax1, 'on');
    set(ax1, 'GridColor', [0.25 0.3 0.4], 'GridAlpha', 0.35);
    camlight(ax1, 'headlight');
    title(ax1, sprintf('Minimum RF ISL Spanning Tree from 1 GS (%s)\n1 GS Link + %d ISLs = %d Total Links | Max Depth = %d Hops', ...
        cfg.isl.gs_name, isl.min_isls_1beam, isl.min_total_links, max_h), ...
        'Color', 'w', 'FontSize', 10.5, 'FontWeight', 'bold');
    xlabel(ax1, 'X [km]'); ylabel(ax1, 'Y [km]'); zlabel(ax1, 'Z [km]');

    %% Panel B: 2D Logical Walker Grid (Plane x Sat-in-Plane) Hop Map
    ax2 = subplot(2, 2, 2, 'Parent', fig);
    hop_grid = zeros(S, P);
    for u = 1:T
        p = isl.elements.plane_id(u);
        s = isl.elements.sat_in_plane(u);
        hop_grid(s, p) = hops(u);
    end
    imagesc(ax2, 1:P, 1:S, hop_grid);
    set(ax2, 'YDir', 'normal', 'Color', [0.08 0.1 0.14], 'XColor', 'w', 'YColor', 'w');
    colormap(ax2, turbo(max_h));
    clim(ax2, [1 max_h]);
    cb = colorbar(ax2);
    cb.Color = 'w';
    cb.Label.String = 'Hops from Ground Station';
    cb.Label.Color = 'w';
    hold(ax2, 'on');

    % Mark root satellite
    p_r = isl.elements.plane_id(root);
    s_r = isl.elements.sat_in_plane(root);
    plot(ax2, p_r, s_r, 'wp', 'MarkerSize', 14, 'MarkerFaceColor', [1 0.9 0.1], 'MarkerEdgeColor', 'k');

    % Overlay hop numbers
    for p = 1:P
        for s = 1:S
            text(ax2, p, s, sprintf('%d', hop_grid(s, p)), ...
                'HorizontalAlignment', 'center', 'Color', 'w', 'FontSize', 7.5, 'FontWeight', 'bold');
        end
    end
    xticks(ax2, 1:P); yticks(ax2, 1:2:S);
    xlabel(ax2, sprintf('Orbital Plane Index (P = 1..%d)', P));
    ylabel(ax2, sprintf('Satellite Index in Plane (S = 1..%d)', S));
    title(ax2, sprintf('Logical Constellation Hop Map (★ = GS Root Sat P%d-S%d, 100%% Mesh LOS)', p_r, s_r), ...
        'Color', 'w', 'FontSize', 10.5, 'FontWeight', 'bold');

    %% Panel C: Hop Count Histogram & Time-Varying Diameter
    ax3 = subplot(2, 2, 4, 'Parent', fig);
    set(ax3, 'Color', [0.08 0.10 0.14], 'XColor', 'w', 'YColor', 'w');
    hold(ax3, 'on');
    hop_bins = 1:max_h;
    counts = histcounts(hops, [hop_bins - 0.5, max_h + 0.5]);
    bh = bar(ax3, hop_bins, counts, 0.68, 'FaceColor', 'flat');
    bh.CData = hop_cmap;
    for k = 1:numel(hop_bins)
        text(ax3, hop_bins(k), counts(k) + 0.8, sprintf('%d', counts(k)), ...
            'HorizontalAlignment', 'center', 'Color', 'w', 'FontSize', 8.5);
    end
    grid(ax3, 'on');
    set(ax3, 'GridColor', [0.3 0.35 0.45], 'GridAlpha', 0.4);
    xticks(ax3, hop_bins);
    ylim(ax3, [0 max(counts)*1.22]);
    xlabel(ax3, 'Hop Distance from Ground Station');
    ylabel(ax3, 'Number of Satellites Reached');
    title(ax3, sprintf('Hop Distribution | Intra ISL = %.0f km, Max Inter ISL = %.0f km | Ka-Band C/N_0 = %.1f dB-Hz', ...
        mean(isl.intra_dist_km), isl.max_inter_km, isl.cn0_isl_dBHz), ...
        'Color', 'w', 'FontSize', 9.5, 'FontWeight', 'bold');
end
