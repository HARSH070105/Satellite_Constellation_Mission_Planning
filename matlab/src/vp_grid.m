function g = vp_grid(dlat, nlon_eq)
% VP_GRID  ~Equal-area global grid (lon count ~ cos(lat); fixes the pole over-sampling of a lat/lon grid)
%          + a regular India box grid (flagged g.india = true; weight 0 in global stats).
    lat = []; lon = []; w = [];
    for la = (-90+dlat/2):dlat:90
        n = max(3, round(nlon_eq*cosd(la)));
        lat = [lat; la*ones(n,1)]; lon = [lon; ((0:n-1)'+0.5)*360/n - 180]; w = [w; cosd(la)/n*ones(n,1)]; %#ok<AGROW>
    end
    w = w/sum(w);
    [LA,LO] = meshgrid(8:3:37, 68:3:97);
    g.lat = [lat; LA(:)]; g.lon = [lon; LO(:)]; g.w = [w; zeros(numel(LA),1)];
    g.india = [false(numel(lat),1); true(numel(LA),1)];
    g.n_global = numel(lat);
end
