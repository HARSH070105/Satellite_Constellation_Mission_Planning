function fig = plot_global_heatmaps(fom, cfg)
% PLOT_GLOBAL_HEATMAPS Global spatial heatmaps of PNT Figures of Merit.
%   2x2 layout:
%     (1) Time-Average Visible Satellites (N_vis)
%     (2) Worst-Case Minimum Visible Satellites over Time (N_vis_min)
%     (3) Time-Average PDOP
%     (4) 95th-Percentile Horizontal Positioning Error (HPE_95 [m])

    fig = figure('Name', 'Baseline-160 Global FoM Heatmaps', ...
                 'Color', 'w', 'Position', [80 60 1440 820]);

    lon = fom.lon_vec;
    lat = fom.lat_vec;

    has_coast = false;
    try
        c = load('coastlines.mat');
        has_coast = true;
    catch
        has_coast = false;
    end

    panels = { ...
        fom.stats.Nvis.time_mean, 'Time-Average Visible Satellites (N_{vis})', 'parula', [8 24], 'Sats'; ...
        fom.stats.Nvis.time_min,  'Worst-Case Minimum Visible Satellites (Time-Min)', 'turbo', [5 20], 'Min Sats'; ...
        fom.stats.PDOP.time_mean, 'Time-Average Position DOP (PDOP)', 'turbo', [1.1 2.4], 'PDOP'; ...
        fom.stats.HPE95.time_p95, '95th-Percentile Horizontal Accuracy (HPE_{95})', 'turbo', [1.0 3.2], 'HPE_{95} [m]' ...
    };

    for k = 1:4
        ax = subplot(2, 2, k, 'Parent', fig);
        data = panels{k, 1};
        ttl  = panels{k, 2};
        cm   = panels{k, 3};
        cl   = panels{k, 4};
        cb_l = panels{k, 5};

        imagesc(ax, lon, lat, data);
        set(ax, 'YDir', 'normal');
        hold(ax, 'on');

        if has_coast
            plot(ax, c.coastlon, c.coastlat, 'k-', 'LineWidth', 0.7);
        end
        % Mark Bengaluru GS
        plot(ax, cfg.isl.gs_lon_deg, cfg.isl.gs_lat_deg, 'w^', 'MarkerFaceColor', 'r', 'MarkerSize', 7);

        colormap(ax, cm);
        clim(ax, cl);
        cb = colorbar(ax);
        cb.Label.String = cb_l;
        cb.Label.FontWeight = 'bold';

        xlim(ax, [-180 170]); ylim(ax, [-90 90]);
        xticks(ax, -180:60:180); yticks(ax, -90:30:90);
        grid(ax, 'on');
        xlabel(ax, 'Longitude [deg]'); ylabel(ax, 'Latitude [deg]');
        title(ax, ttl, 'FontSize', 11, 'FontWeight', 'bold');
    end

    sgtitle(fig, sprintf('%s Global Performance Maps (Mask = %.0f^{\\circ}, Availability = %.2f%%, UERE = %.2f m)', ...
        cfg.baseline.short_name, fom.mask_deg, fom.Avail_pct, cfg.pnt.uere_1sigma_m), ...
        'FontSize', 13, 'FontWeight', 'bold');
end
