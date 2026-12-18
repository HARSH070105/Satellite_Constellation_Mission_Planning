function [out, life] = vp_disposal(c, B, quiet)
% VP_DISPOSAL  Disposal/deorbit trade vs altitude: perigee needed for 25-yr (IADC) / 5-yr (FCC) decay and the delta-V
%   (impulsive apogee burn), graveyard raise above 2200 km, spiral-to-450 km. Uses an orbit-averaged drag integrator.
%   Atmosphere: piecewise exponential, approximate moderate solar activity (+/- 2-3x with solar cycle).
    if nargin < 2, B = 50; end
    if nargin < 3, quiet = false; end
    life = @(hp,ha,solar) life_years(hp,ha,B,solar,300,c);
    H = [1000 1100 1220 1250 1280 1400 1500];
    out = struct('h',{},'perigee25',{},'dv25',{},'perigee5',{},'dv5',{},'dv_grave',{},'dv_spiral',{});
    if ~quiet, fprintf('  h[km] | 25yr: perigee dv[m/s] | 5yr: perigee dv[m/s] | graveyard(2200) | spiral->450\n'); end
    for h = H
        p25 = perigee_for_life(h,25,B,1,c); p5 = perigee_for_life(h,5,B,1,c);
        o.h=h; o.perigee25=p25; o.dv25=dv_lower(h,p25,c); o.perigee5=p5; o.dv5=dv_lower(h,p5,c);
        o.dv_grave = dv_raise(h,2200,c); o.dv_spiral = abs(sqrt(c.mu/(c.Re+h))-sqrt(c.mu/(c.Re+450)))*1e3;
        out(end+1) = o; %#ok<AGROW>
        if ~quiet, fprintf('  %5d | %6.0f %6.0f | %6.0f %6.0f | %6.0f | %6.0f\n', h,p25,o.dv25,p5,o.dv5,o.dv_grave,o.dv_spiral); end
    end
end

function r = rho(h, solar)
    T = [0 1.225 7.249; 100 5.297e-7 5.877; 150 2.070e-9 25.5; 200 2.789e-10 37.1; 250 7.248e-11 45.5; 300 2.418e-11 53.6; ...
         350 9.518e-12 53.3; 400 3.725e-12 58.5; 450 1.585e-12 60.8; 500 6.967e-13 63.8; 600 1.454e-13 71.8; 700 3.614e-14 88.7; ...
         800 1.170e-14 124.6; 900 5.245e-15 181.1; 1000 3.019e-15 268.0; 1250 1.2e-15 300.0; 1500 5.0e-16 350.0];
    hc = h(:); i = max(sum(hc >= T(:,1)', 2), 1);
    r = solar*T(i,2).*exp(-(hc - T(i,1))./T(i,3)); r = reshape(r, size(h));
end

function yrs = life_years(hp, ha, B, solar, cap, c)
    rp = c.Re+hp; ra = c.Re+ha; a = (rp+ra)/2; e = max((ra-rp)/(ra+rp),1e-5);
    t = 0; tmax = cap*3.15576e7; E = linspace(0,2*pi,97); E(end) = [];
    while t < tmax
        if a*(1-e)-c.Re < 120, yrs = t/3.15576e7; return; end
        r = a*(1-e*cos(E)); h = r-c.Re; v = sqrt(c.mu*(2./r-1/a));
        f = 0.5*rho(h,solar).*(v*1e3).^2/B/1e3;
        cv = (cos(E)-e)./(1-e*cos(E)); wg = 1-e*cos(E);
        da = mean(-2*a^2*v/c.mu.*f.*wg); de = mean(-2*(e+cv)./v.*f.*wg);
        dt = min([0.25/max(abs(da),1e-18), 2e-4/max(abs(de),1e-18), 30*86400]); dt = max(dt,600);
        a = a+da*dt; e = max(e+de*dt,1e-5); t = t+dt;
    end
    yrs = cap;
end

function hp = perigee_for_life(h, yrs, B, solar, c)
    lo = 150; hi = h-1;
    if life_years(hi,h,B,solar,yrs*3,c) <= yrs, hp = hi; return; end
    for k = 1:22
        mid = (lo+hi)/2;
        if life_years(mid,h,B,solar,yrs*3,c) <= yrs, lo = mid; else, hi = mid; end
    end
    hp = lo;
end

function dv = dv_lower(h, hp, c)
    r = c.Re+h; rp = c.Re+hp; at = (r+rp)/2; dv = (sqrt(c.mu/r)-sqrt(c.mu*(2/r-1/at)))*1e3;
end
function dv = dv_raise(h, h2, c)
    r1 = c.Re+h; r2 = c.Re+h2; at = (r1+r2)/2;
    dv = ((sqrt(c.mu*(2/r1-1/at))-sqrt(c.mu/r1)) + (sqrt(c.mu/r2)-sqrt(c.mu*(2/r2-1/at))))*1e3;
end
