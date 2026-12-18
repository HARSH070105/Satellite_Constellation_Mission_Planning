function h_earth = draw_earth_3d(ax, Re, dark_mode)
% DRAW_EARTH_3D Renders a 3D WGS-84 Earth sphere with topography/continents if available.
%   Works with zero toolboxes: uses MATLAB built-in topo.mat if available on path,
%   with a clean shaded ocean-blue + lat/lon graticule fallback.

    if nargin < 3
        dark_mode = true;
    end

    [xs, ys, zs] = sphere(72);
    X = Re * xs;
    Y = Re * ys;
    Z = Re * zs;

    has_topo = false;
    try
        s = load('topo.mat', 'topo');
        if isfield(s, 'topo')
            topo_data = s.topo;
            % Shift topo so 0..360 aligns with -180..180 lon of sphere()
            topo_shifted = [topo_data(:, 181:360), topo_data(:, 1:180)];
            has_topo = true;
        end
    catch
        has_topo = false;
    end

    hold(ax, 'on');
    if has_topo
        h_earth = surf(ax, X, Y, Z, topo_shifted, ...
            'FaceColor', 'texturemap', 'EdgeColor', 'none', 'FaceLighting', 'gouraud');
        % Earth ocean/land colormap
        cmap_ocean = [linspace(0.04, 0.10, 32)', linspace(0.14, 0.36, 32)', linspace(0.32, 0.62, 32)'];
        cmap_land  = [linspace(0.18, 0.45, 32)', linspace(0.40, 0.38, 32)', linspace(0.18, 0.22, 32)'];
        colormap(ax, [cmap_ocean; cmap_land]);
        clim(ax, [-6000 5500]);
    else
        h_earth = surf(ax, X, Y, Z, ...
            'FaceColor', [0.08 0.22 0.42], 'EdgeColor', 'none', ...
            'FaceAlpha', 0.96, 'FaceLighting', 'gouraud');
    end

    % Subtle lat/lon graticule lines just above surface
    r_grat = Re * 1.004;
    grat_col = [0.35 0.55 0.78];
    if ~dark_mode
        grat_col = [0.55 0.65 0.75];
    end
    lon_grid = linspace(-180, 180, 121);
    for lat = -60:30:60
        plot3(ax, r_grat*cosd(lat)*cosd(lon_grid), r_grat*cosd(lat)*sind(lon_grid), ...
            r_grat*sind(lat)*ones(size(lon_grid)), ':', 'Color', grat_col, 'LineWidth', 0.6);
    end
    lat_grid = linspace(-90, 90, 91);
    for lon = -150:30:180
        plot3(ax, r_grat*cosd(lat_grid)*cosd(lon), r_grat*cosd(lat_grid)*sind(lon), ...
            r_grat*sind(lat_grid), ':', 'Color', grat_col, 'LineWidth', 0.6);
    end

    % Equator highlight
    plot3(ax, r_grat*cosd(lon_grid), r_grat*sind(lon_grid), zeros(size(lon_grid)), ...
        '-', 'Color', [0.45 0.75 0.95], 'LineWidth', 0.9);
end
