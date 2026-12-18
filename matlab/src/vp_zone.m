function m = vp_zone(g, zone)
% VP_ZONE  Logical mask over grid points. Global zones use only the equal-area points; 'india' only the India grid.
    la = g.lat; lo = g.lon; gl = ~g.india;
    switch zone
        case 'core',   m = gl & la>=-20 & la<=55;          % best-coverage band 55N..20S
        case 'ext',    m = gl & abs(la)<=70;               % good-coverage band 70N..70S
        case 'global', m = gl;
        case 'polar',  m = gl & abs(la)>70;
        case 'india',  m = g.india;
    end
end
