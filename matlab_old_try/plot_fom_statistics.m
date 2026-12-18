function fig = plot_fom_statistics(fom, t_vec, cfg)
% PLOT_FOM_STATISTICS Statistical FoM decomposition across Time, Latitude, and Longitude.
%   Addresses Deliverable 3:
%     - Panel A: Latitude Profile of Visible Satellites (Mean, Min, Max, 5th Pct)
%     - Panel B: Latitude Profile of PDOP (Mean, Min, Max, 95th Pct)
%     - Panel C: Time-Series PDOP at Equatorial (0N), Bengaluru (13N), Mid-Lat (45N), Polar (80N)
%     - Panel D: Longitude Uniformity (Mean & P95 PDOP across -180..+170 deg)
%     - Panel E: Global Empirical CDF of PDOP, GDOP, HDOP, VDOP
%     - Panel F: Regional Band Bar Comparison (Equatorial vs Mid-Lat vs Polar)

    fig = figure('Name', 'Baseline-160 FoM Statistical Analysis (Time / Lat / Lon)', ...
                 'Color', 'w', 'Position', [70 50 1480 860]);

    lat = fom.lat_vec(:);
    lon = fom.lon_vec(:);
    t_min = t_vec / 60.0;

    %% Panel A: Latitude Profile - Visible Satellites
    ax1 = subplot(2, 3, 1, 'Parent', fig);
    hold(ax1, 'on');
    fill_band(ax1, lat, fom.stats.Nvis.lat_min, fom.stats.Nvis.lat_max, [0.75 0.88 1.0], 0.45, 'Min–Max Envelope');
    plot(ax1, lat, fom.stats.Nvis.lat_mean, 'b-', 'LineWidth', 2.0, 'DisplayName', 'Mean N_{vis}');
    plot(ax1, lat, fom.stats.Nvis.lat_p05,  'g--', 'LineWidth', 1.6, 'DisplayName', '5th Percentile');
    plot(ax1, lat, fom.stats.Nvis.lat_min,  'r:', 'LineWidth', 1.5, 'DisplayName', 'Absolute Min');
    yline(ax1, 4, 'k--', 'LineWidth', 1.2, 'DisplayName', '4-Sat Threshold');
    xlim(ax1, [-90 90]); ylim(ax1, [0 max(fom.stats.Nvis.lat_max)+2]);
    grid(ax1, 'on');
    xlabel(ax1, 'Latitude [deg]'); ylabel(ax1, 'Visible Satellites [-]');
    title(ax1, 'Visibility vs. Latitude (Across Time & Lon)', 'FontWeight', 'bold');
    legend(ax1, 'Location', 'northwest', 'FontSize', 8);

    %% Panel B: Latitude Profile - PDOP
    ax2 = subplot(2, 3, 2, 'Parent', fig);
    hold(ax2, 'on');
    fill_band(ax2, lat, fom.stats.PDOP.lat_min, fom.stats.PDOP.lat_p95, [0.85 0.92 1.0], 0.55, 'Min–P95 Envelope');
    plot(ax2, lat, fom.stats.PDOP.lat_mean, 'b-',  'LineWidth', 2.0, 'DisplayName', 'Mean PDOP');
    plot(ax2, lat, fom.stats.PDOP.lat_p95,  'm--', 'LineWidth', 1.8, 'DisplayName', '95th Percentile');
    plot(ax2, lat, fom.stats.PDOP.lat_max,  'r:',  'LineWidth', 1.4, 'DisplayName', 'Absolute Max');
    xlim(ax2, [-90 90]); ylim(ax2, [0.8 min(5.0, max(fom.stats.PDOP.lat_max)+0.3)]);
    grid(ax2, 'on');
    xlabel(ax2, 'Latitude [deg]'); ylabel(ax2, 'PDOP [-]');
    title(ax2, 'PDOP Bounds vs. Latitude (Across Time & Lon)', 'FontWeight', 'bold');
    legend(ax2, 'Location', 'northeast', 'FontSize', 8);

    %% Panel C: Time-Series PDOP at Representative User Latitudes
    ax3 = subplot(2, 3, 3, 'Parent', fig);
    hold(ax3, 'on');
    ref_lats = [0, 15, 45, 80];
    ref_names = {'Equator (0^{\circ}N)', 'Bengaluru Band (15^{\circ}N)', 'Mid-Lat (45^{\circ}N)', 'Polar (80^{\circ}N)'};
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19; 0.49 0.18 0.56];
    [~, lon0_idx] = min(abs(lon - 80));
    for r = 1:numel(ref_lats)
        [~, li] = min(abs(lat - ref_lats(r)));
        ts = squeeze(fom.PDOP(li, lon0_idx, :));
        plot(ax3, t_min, ts, '-', 'Color', cols(r, :), 'LineWidth', 1.5, 'DisplayName', ref_names{r});
    end
    xlim(ax3, [0 t_min(end)]);
    ylim(ax3, [0.9 3.6]);
    grid(ax3, 'on');
    xlabel(ax3, 'Simulation Time [min]'); ylabel(ax3, 'Instantaneous PDOP [-]');
    title(ax3, 'PDOP Time-Series Across Representative Latitudes', 'FontWeight', 'bold');
    legend(ax3, 'Location', 'northeast', 'FontSize', 8);

    %% Panel D: Longitude Uniformity (Across Time & Latitude)
    ax4 = subplot(2, 3, 4, 'Parent', fig);
    hold(ax4, 'on');
    plot(ax4, lon, fom.stats.PDOP.lon_mean, 'b-o', 'MarkerSize', 3, 'LineWidth', 1.6, 'DisplayName', 'Mean PDOP');
    plot(ax4, lon, fom.stats.PDOP.lon_p95,  'm-s', 'MarkerSize', 3, 'LineWidth', 1.6, 'DisplayName', '95th Pct PDOP');
    plot(ax4, lon, fom.stats.PDOP.lon_max,  'r:',  'LineWidth', 1.4, 'DisplayName', 'Max PDOP');
    xlim(ax4, [-180 170]); ylim(ax4, [1.0 3.8]);
    grid(ax4, 'on');
    xlabel(ax4, 'Longitude [deg]'); ylabel(ax4, 'PDOP [-]');
    title(ax4, 'Longitudinal Uniformity (Walker Plane Symmetry)', 'FontWeight', 'bold');
    legend(ax4, 'Location', 'northeast', 'FontSize', 8);

    %% Panel E: Global Empirical CDF of DOP Metrics
    ax5 = subplot(2, 3, 5, 'Parent', fig);
    hold(ax5, 'on');
    dop_fields = {'HDOP', 'VDOP', 'PDOP', 'GDOP'};
    dop_cols   = [0.00 0.45 0.74; 0.47 0.67 0.19; 0.85 0.33 0.10; 0.49 0.18 0.56];
    for d = 1:numel(dop_fields)
        vals = fom.(dop_fields{d});
        vals = sort(vals(~isnan(vals)));
        if numel(vals) > 2000
            idx_s = round(linspace(1, numel(vals), 2000));
            vals = vals(idx_s);
        end
        cdf_y = linspace(0, 100, numel(vals));
        plot(ax5, vals, cdf_y, '-', 'Color', dop_cols(d, :), 'LineWidth', 1.8, 'DisplayName', dop_fields{d});
    end
    yline(ax5, 95, 'k--', '95th Percentile', 'LabelHorizontalAlignment', 'left', ...
        'FontSize', 8, 'HandleVisibility', 'off');
    xlim(ax5, [0.5 3.6]); ylim(ax5, [0 100]);
    grid(ax5, 'on');
    xlabel(ax5, 'DOP Value [-]'); ylabel(ax5, 'Cumulative Probability [%]');
    title(ax5, 'Global Empirical CDF of DOP Metrics', 'FontWeight', 'bold');
    legend(ax5, 'Location', 'southeast', 'FontSize', 8);

    %% Panel F: Regional Band Summary (Equatorial vs Mid-Lat vs Polar)
    ax6 = subplot(2, 3, 6, 'Parent', fig);
    bands = {'Equatorial\n(|lat|\\le20^{\\circ})', 'Mid-Lat\n(20^{\\circ}<|lat|\\le60^{\\circ})', 'Polar\n(|lat|>60^{\\circ})'};
    b_mean = [fom.stats.PDOP.band_eq.mean, fom.stats.PDOP.band_mid.mean, fom.stats.PDOP.band_pol.mean];
    b_p95  = [fom.stats.PDOP.band_eq.p95,  fom.stats.PDOP.band_mid.p95,  fom.stats.PDOP.band_pol.p95];
    b_max  = [fom.stats.PDOP.band_eq.max,  fom.stats.PDOP.band_mid.max,  fom.stats.PDOP.band_pol.max];

    bar_mat = [b_mean; b_p95; b_max]';
    bh = bar(ax6, bar_mat, 'grouped');
    bh(1).FaceColor = [0.20 0.55 0.85];
    bh(2).FaceColor = [0.85 0.45 0.15];
    bh(3).FaceColor = [0.75 0.20 0.25];
    set(ax6, 'XTick', 1:3, 'XTickLabel', {'Equatorial', 'Mid-Latitude', 'Polar'});
    grid(ax6, 'on');
    ylabel(ax6, 'PDOP [-]');
    title(ax6, 'PDOP Statistical Bounds by Latitude Zone', 'FontWeight', 'bold');
    legend(ax6, {'Average', '95th Percentile', 'Max (Worst-Case)'}, 'Location', 'northwest', 'FontSize', 8);
    ylim(ax6, [0 max(b_max)*1.18]);

    sgtitle(fig, sprintf('%s Statistical Performance Breakdown (%.0f^{\\circ} Mask, %.1f h Window)', ...
        cfg.baseline.short_name, fom.mask_deg, t_vec(end)/3600), 'FontSize', 13, 'FontWeight', 'bold');
end

function fill_band(ax, x, y_lo, y_hi, col, alpha_val, disp_name)
    valid = ~isnan(y_lo) & ~isnan(y_hi);
    xv = x(valid);
    yl = y_lo(valid);
    yh = y_hi(valid);
    fill(ax, [xv; flipud(xv)], [yl; flipud(yh)], col, 'EdgeColor', 'none', ...
        'FaceAlpha', alpha_val, 'DisplayName', disp_name);
end
