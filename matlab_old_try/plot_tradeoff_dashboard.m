function fig = plot_tradeoff_dashboard(trade, cfg)
% PLOT_TRADEOFF_DASHBOARD Visualizes altitude trade space, candidate Pareto front, & weighted scores.
%   Addresses Deliverable 1 (Constellation Architecture, Trade-Offs, & Priority Ranking).

    fig = figure('Name', 'Baseline-160 Architecture Trade-Off Dashboard', ...
                 'Color', 'w', 'Position', [90 70 1460 820]);

    alt = trade.alt;
    cands = trade.candidates;
    Nc = numel(cands);

    %% Panel A: Altitude Trade Space (Footprint Coverage vs Radiation TID)
    ax1 = subplot(2, 2, 1, 'Parent', fig);
    yyaxis(ax1, 'left');
    plot(ax1, alt.h_km, alt.min_sats_4x, 'b-o', 'LineWidth', 1.8, 'MarkerSize', 4);
    ylabel(ax1, 'Theoretical 4-Fold Sat Floor (4 / cov)');
    ylim(ax1, [40 240]);

    yyaxis(ax1, 'right');
    plot(ax1, alt.h_km, alt.rad_dose_krad, 'r-s', 'LineWidth', 1.8, 'MarkerSize', 4);
    ylabel(ax1, '7.5-yr Radiation TID Proxy [krad(Si)]');
    ylim(ax1, [0 180]);

    hold(ax1, 'on');
    xline(ax1, cfg.baseline.h_km, 'k--', 'LineWidth', 1.5, ...
        'Label', sprintf('Selected: %.0f km', cfg.baseline.h_km), ...
        'LabelVerticalAlignment', 'top');
    % Shade sweet-spot orbital band 1100-1350 km
    patch(ax1, [1100 1350 1350 1100], [0 0 180 180], [0.2 0.8 0.3], ...
        'FaceAlpha', 0.12, 'EdgeColor', 'none');
    grid(ax1, 'on');
    xlabel(ax1, 'Circular Altitude [km]');
    title(ax1, 'Altitude Trade: Fleet Size Floor vs. Inner Van Allen Radiation', 'FontWeight', 'bold');

    %% Panel B: Altitude Sustainability & Link Budget (Deorbit dV vs FSPL)
    ax2 = subplot(2, 2, 2, 'Parent', fig);
    yyaxis(ax2, 'left');
    plot(ax2, alt.h_km, alt.deorbit_dv_ms, 'm-^', 'LineWidth', 1.8, 'MarkerSize', 4);
    ylabel(ax2, 'Deorbit \DeltaV to 450 km Perigee [m/s]');

    yyaxis(ax2, 'right');
    plot(ax2, alt.h_km, alt.fspl_edge_dB, 'Color', [0.0 0.55 0.35], 'LineWidth', 1.8, 'Marker', 'd', 'MarkerSize', 4);
    ylabel(ax2, 'L1 Edge-of-Coverage FSPL [dB]');

    hold(ax2, 'on');
    xline(ax2, cfg.baseline.h_km, 'k--', 'LineWidth', 1.5);
    grid(ax2, 'on');
    xlabel(ax2, 'Circular Altitude [km]');
    title(ax2, 'Orbital Sustainability (\DeltaV) vs. RF Link Path Loss', 'FontWeight', 'bold');

    %% Panel C: Candidate Constellation Pareto Front (Fleet Size vs P95 PDOP)
    ax3 = subplot(2, 2, 3, 'Parent', fig);
    hold(ax3, 'on');
    T_vals    = [cands.T];
    p95_vals  = [cands.p95_pdop];
    avail_vals = [cands.avail_pct];

    y_cap = 9.0;
    for c = 1:Nc
        is_base = contains(cands(c).name, 'Baseline');
        y_plot = min(y_cap - 0.3, p95_vals(c));
        if is_base
            scatter(ax3, T_vals(c), y_plot, 180, [0.1 0.65 0.25], 'p', 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
        else
            scatter(ax3, T_vals(c), y_plot, 95, avail_vals(c), 'o', 'filled', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
        end
        if p95_vals(c) > y_cap
            lbl = sprintf('%d/%d (P95=%.1f, %.1f%%)', cands(c).T, cands(c).P, p95_vals(c), avail_vals(c));
        else
            lbl = sprintf('%d/%d @ %dkm (%.1f%%)', cands(c).T, cands(c).P, cands(c).h_km, avail_vals(c));
        end
        if T_vals(c) >= 195
            text(ax3, T_vals(c) - 3.5, y_plot + 0.25, lbl, 'FontSize', 7.8, ...
                'HorizontalAlignment', 'right', 'FontWeight', ternary_str(is_base, 'bold', 'normal'));
        else
            text(ax3, T_vals(c) + 3.0, y_plot + 0.12, lbl, 'FontSize', 7.8, ...
                'FontWeight', ternary_str(is_base, 'bold', 'normal'));
        end
    end
    colormap(ax3, 'parula');
    clim(ax3, [75 100]);
    cb = colorbar(ax3);
    cb.Label.String = 'Global Availability [%]';
    xlim(ax3, [108 232]);
    ylim(ax3, [1.5 y_cap]);
    grid(ax3, 'on');
    xlabel(ax3, 'Total Satellites (T) [CAPEX Proxy]');
    ylabel(ax3, 'Global 95th-Percentile PDOP [-]');
    title(ax3, 'Architecture Trade Space: CAPEX vs. 95% PDOP & Availability', 'FontWeight', 'bold');

    %% Panel D: Weighted Commercial PNT Score Breakdown
    ax4 = subplot(2, 2, 4, 'Parent', fig);
    score_mat = [ ...
        0.40 * [cands.score_user]', ...
        0.25 * [cands.score_eff]',  ...
        0.20 * [cands.score_lnch]', ...
        0.15 * [cands.score_sust]'  ...
    ];
    short_names = cell(Nc, 1);
    for c = 1:Nc
        short_names{c} = sprintf('%d/%d (%dkm)', cands(c).T, cands(c).P, cands(c).h_km);
        if contains(cands(c).name, 'Baseline')
            short_names{c} = ['* ' short_names{c} ' *'];
        elseif contains(cands(c).name, 'Polar')
            short_names{c} = [short_names{c} ' 86d'];
        end
    end

    bh = barh(ax4, score_mat, 'stacked');
    bh(1).FaceColor = [0.00 0.45 0.74];
    bh(2).FaceColor = [0.30 0.75 0.45];
    bh(3).FaceColor = [0.93 0.69 0.13];
    bh(4).FaceColor = [0.64 0.35 0.78];

    set(ax4, 'YTick', 1:Nc, 'YTickLabel', short_names, 'FontSize', 8.5);
    xlim(ax4, [0 105]);
    grid(ax4, 'on');
    xlabel(ax4, 'Weighted Commercial PNT Score [0–100]');
    title(ax4, 'Ranked Mission Trade-Off Scores (Priority Weighted)', 'FontWeight', 'bold');
    legend(ax4, {'User PNT (40%)', 'Efficiency (25%)', 'Launch (20%)', 'Sustainability (15%)'}, ...
        'Location', 'southeast', 'FontSize', 7.5);

    sgtitle(fig, [cfg.baseline.short_name ' System Trade-Off & Commercial Priority Evaluation'], ...
        'FontSize', 13, 'FontWeight', 'bold');
end

function out = ternary_str(cond, a, b)
    if cond, out = a; else, out = b; end
end
