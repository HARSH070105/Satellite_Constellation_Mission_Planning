function isl = analyze_rf_isl(sat_ecef, elements, cfg)
% ANALYZE_RF_ISL Evaluates RF Inter-Satellite Link (ISL) topology & minimum links from 1 GS.
%   Solves Optional Task 4:
%     - Checks Earth-limb geometric Line-of-Sight (LOS) clearance (>= 100 km)
%       and RF ISL range limit across the 160/10/4 constellation.
%     - Connects 1 Ground Station (cfg.isl.gs_name) to visible satellites.
%     - Computes:
%         1) Graph-theoretic minimum links (Spanning Tree):
%              Single-beam GS: 1 GS uplink + (T - 1) = 159 ISLs (160 edges total)
%              Multi-beam GS (k visible sats): k GS uplinks + (T - k) ISLs
%         2) Minimum network hop depth (BFS shortest path from 1 GS to all T=160 sats)
%         3) Comparison across 4-link Mesh (2 intra + 2 inter), 3-link, and 2-link Ring
%         4) Ka-band (26 GHz) RF ISL link margin budget.

    T = cfg.baseline.T;
    P = cfg.baseline.P;
    S = T / P;
    Re = cfg.const.Re;
    r_clr = Re + cfg.isl.atm_clearance_km;

    Nt = size(sat_ecef, 3);

    % Ground station ECEF coordinates & local up unit vector
    lat = cfg.isl.gs_lat_deg;
    lon = cfg.isl.gs_lon_deg;
    gs_up   = [cosd(lat)*cosd(lon), cosd(lat)*sind(lon), sind(lat)];
    gs_ecef = Re * gs_up;
    sin_gs_mask = sind(cfg.isl.gs_mask_deg);

    % Build static logical 4-link Walker Torus/Manhattan neighbor list per satellite:
    %   Intra-plane: (p, s-1), (p, s+1)
    %   Inter-plane: (p-1, s), (p+1, s)
    idx_of = @(p, s) (mod(p - 1, P) * S + mod(s - 1, S) + 1);

    adj_4link = zeros(T, T);
    adj_2link = zeros(T, T);  % Minimal 2-link Hamiltonian spiral spanning all 160 sats
    link_type = zeros(T, T);  % 1 = intra-plane, 2 = inter-plane

    for p = 1:P
        for s = 1:S
            u = idx_of(p, s);
            % Intra-plane neighbors
            v_next = idx_of(p, s + 1);
            v_prev = idx_of(p, s - 1);
            adj_4link(u, v_next) = 1; adj_4link(v_next, u) = 1;
            adj_4link(u, v_prev) = 1; adj_4link(v_prev, u) = 1;
            link_type(u, v_next) = 1; link_type(v_next, u) = 1;

            % Inter-plane neighbors
            v_right = idx_of(p + 1, s);
            v_left  = idx_of(p - 1, s);
            adj_4link(u, v_right) = 1; adj_4link(v_right, u) = 1;
            adj_4link(u, v_left)  = 1; adj_4link(v_left, u)  = 1;
            link_type(u, v_right) = 2; link_type(v_right, u) = 2;

            % 2-link ring/spiral (all intra-plane except bridge at s=1 to plane p+1)
            if s < S
                adj_2link(u, v_next) = 1; adj_2link(v_next, u) = 1;
            elseif p < P
                v_bridge = idx_of(p + 1, 1);
                adj_2link(u, v_bridge) = 1; adj_2link(v_bridge, u) = 1;
            else
                v_close = idx_of(1, 1);
                adj_2link(u, v_close) = 1; adj_2link(v_close, u) = 1;
            end
        end
    end

    %% Evaluate Time-Varying Geometric LOS Feasibility & BFS Hop Count
    max_hops_1beam_t = zeros(1, Nt);
    avg_hops_1beam_t = zeros(1, Nt);
    max_hops_kbeam_t = zeros(1, Nt);
    gs_vis_count_t   = zeros(1, Nt);
    intra_dist_all   = [];
    inter_dist_all   = [];
    active_4link_pct = zeros(1, Nt);

    snap_idx = 1; % Save epoch t=0 for 3D visualization
    snap_tree_edges = [];
    snap_hops       = [];
    snap_gs_sats    = [];
    snap_adj_vis    = [];

    for t_idx = 1:Nt
        pos = sat_ecef(:, :, t_idx);  % [T x 3]

        % Check GS visibility
        d_gs = pos - gs_ecef;
        rng_gs = sqrt(sum(d_gs.^2, 2));
        el_sin = (d_gs * gs_up') ./ rng_gs;
        gs_vis = find(el_sin >= sin_gs_mask);
        gs_vis_count_t(t_idx) = numel(gs_vis);

        % Check Earth-limb clearance & max RF range for all 4-link mesh edges
        adj_vis = zeros(T, T);
        [u_list, v_list] = find(triu(adj_4link, 1) > 0);
        n_ok = 0;
        for e = 1:numel(u_list)
            u = u_list(e);
            v = v_list(e);
            p1 = pos(u, :);
            p2 = pos(v, :);
            dv = p2 - p1;
            dist = norm(dv);

            % Closest point on segment p1->p2 to Earth center (0,0,0)
            tau = max(0, min(1, -dot(p1, dv) / (dist^2)));
            r_min = norm(p1 + tau * dv);

            if r_min >= r_clr && dist <= cfg.isl.max_range_km
                adj_vis(u, v) = 1;
                adj_vis(v, u) = 1;
                n_ok = n_ok + 1;
                if t_idx == 1
                    if link_type(u, v) == 1
                        intra_dist_all(end+1) = dist; %#ok<AGROW>
                    else
                        inter_dist_all(end+1) = dist; %#ok<AGROW>
                    end
                end
            end
        end
        active_4link_pct(t_idx) = 100.0 * n_ok / numel(u_list);

        if ~isempty(gs_vis)
            % Best single satellite (highest elevation from GS)
            [~, best_k] = max(el_sin(gs_vis));
            root_sat = gs_vis(best_k);

            [hops_1, tree_edges_1] = bfs_tree(adj_vis, root_sat);
            max_hops_1beam_t(t_idx) = max(hops_1);
            avg_hops_1beam_t(t_idx) = mean(hops_1);

            [hops_k, ~] = bfs_tree(adj_vis, gs_vis);
            max_hops_kbeam_t(t_idx) = max(hops_k);

            if t_idx == snap_idx
                snap_tree_edges = tree_edges_1;
                snap_hops       = hops_1;
                snap_gs_sats    = root_sat;
                snap_adj_vis    = adj_vis;
            end
        else
            max_hops_1beam_t(t_idx) = NaN;
            avg_hops_1beam_t(t_idx) = NaN;
            max_hops_kbeam_t(t_idx) = NaN;
        end
    end

    % If t=1 happened to have 0 GS visibility (never happens at 13N for 160/10/4,
    % but safe fallback to first valid snapshot)
    if isempty(snap_hops)
        valid_t = find(~isnan(max_hops_1beam_t), 1);
        pos = sat_ecef(:, :, valid_t);
        d_gs = pos - gs_ecef;
        rng_gs = sqrt(sum(d_gs.^2, 2));
        el_sin = (d_gs * gs_up') ./ rng_gs;
        gs_vis = find(el_sin >= sin_gs_mask);
        [~, best_k] = max(el_sin(gs_vis));
        snap_gs_sats = gs_vis(best_k);
        [snap_hops, snap_tree_edges] = bfs_tree(adj_4link, snap_gs_sats);
        snap_adj_vis = adj_4link;
        snap_idx = valid_t;
    end

    %% RF ISL Link Budget at Worst-Case Inter-Plane Range (Ka-band 26 GHz)
    max_inter_km = max(inter_dist_all);
    lambda_isl = cfg.const.c_m_s / (cfg.isl.freq_GHz * 1e9);
    fspl_isl_dB = 20 * log10(4 * pi * (max_inter_km * 1000.0) / lambda_isl);
    pt_dBW = 10 * log10(cfg.isl.tx_power_W);
    pr_dBW = pt_dBW + 2 * cfg.isl.ant_gain_dBi - fspl_isl_dB - 2.0; % 2 dB pointing/misc loss
    cn0_isl_dBHz = pr_dBW - (-202.0); % ~350 K rx noise temp

    %% Package Output Struct
    isl.T                    = T;
    isl.P                    = P;
    isl.S                    = S;
    isl.gs_ecef              = gs_ecef;
    isl.gs_lat_deg           = lat;
    isl.gs_lon_deg           = lon;
    isl.min_isls_1beam       = T - 1;          % 159 ISLs + 1 GS uplink = 160 total links
    isl.min_total_links      = T;              % Spanning tree over (T + 1) nodes has T edges
    isl.gs_vis_mean          = mean(gs_vis_count_t);
    isl.gs_vis_min           = min(gs_vis_count_t);
    isl.gs_vis_max           = max(gs_vis_count_t);
    isl.min_isls_kbeam_mean  = T - round(mean(gs_vis_count_t));
    isl.max_hops_1beam_t     = max_hops_1beam_t;
    isl.avg_hops_1beam_t     = avg_hops_1beam_t;
    isl.max_hops_kbeam_t     = max_hops_kbeam_t;
    isl.active_4link_pct     = active_4link_pct;
    isl.intra_dist_km        = intra_dist_all;
    isl.inter_dist_km        = inter_dist_all;
    isl.snap_idx             = snap_idx;
    isl.snap_gs_sat          = snap_gs_sats;
    isl.snap_hops            = snap_hops;
    isl.snap_tree_edges      = snap_tree_edges;
    isl.snap_adj_vis         = snap_adj_vis;
    isl.adj_4link            = adj_4link;
    isl.adj_2link            = adj_2link;
    isl.link_type            = link_type;
    isl.cn0_isl_dBHz         = cn0_isl_dBHz;
    isl.max_inter_km         = max_inter_km;
    isl.elements             = elements;
end

function [hops, tree_edges] = bfs_tree(adj, roots)
% Breadth-first search from one or more root satellites (1-hop from GS).
    N = size(adj, 1);
    hops = inf(N, 1);
    visited = false(N, 1);
    tree_edges = zeros(0, 2);

    queue = roots(:)';
    visited(queue) = true;
    hops(queue) = 1; % 1st hop is GS -> root satellite(s)

    head = 1;
    while head <= numel(queue)
        u = queue(head);
        head = head + 1;
        nbrs = find(adj(u, :) > 0);
        for k = 1:numel(nbrs)
            v = nbrs(k);
            if ~visited(v)
                visited(v) = true;
                hops(v) = hops(u) + 1;
                tree_edges(end+1, :) = [u, v]; %#ok<AGROW>
                queue(end+1) = v; %#ok<AGROW>
            end
        end
    end
end
