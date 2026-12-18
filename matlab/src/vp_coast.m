function [clon, clat] = vp_coast()
% VP_COAST  Coastline polyline (NaN-separated) from MATLAB's built-in topo.mat sea-level contour (no toolbox needed).
    clon = []; clat = [];
    try
        s = load('topo.mat','topo'); lonv = 0.5:359.5; latv = -89.5:89.5;
        C = contourc(lonv, latv, s.topo, [0 0]); k = 1;
        while k < size(C,2)
            n = C(2,k); x = C(1,k+1:k+n); y = C(2,k+1:k+n); x(x>180) = x(x>180)-360;
            j = find(abs(diff(x))>180); for q = numel(j):-1:1, x = [x(1:j(q)) NaN x(j(q)+1:end)]; y = [y(1:j(q)) NaN y(j(q)+1:end)]; end %#ok<AGROW>
            clon = [clon x NaN]; clat = [clat y NaN]; k = k+n+1; %#ok<AGROW>
        end
    catch
    end
end
