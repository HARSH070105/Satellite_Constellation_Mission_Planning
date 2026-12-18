function el = vp_build(shells, c)
% VP_BUILD  Per-satellite orbital elements for a struct array of shells (J2 secular rates, circular orbits).
    f = {'a','inc','raan0','u0','shell','plane','slot','raan_dot','u_dot'};
    for k = 1:numel(f), el.(f{k}) = []; end
    gp = 0;
    for si = 1:numel(shells)
        sh = shells(si); a = c.Re + sh.h;
        inc_d = sh.inc; if isnan(inc_d), inc_d = vp_sso_inc(sh.h, c); end
        inc = deg2rad(inc_d);
        n0 = sqrt(c.mu/a^3); fac = 1.5*c.J2*(c.Re/a)^2*n0;
        rd = -fac*cos(inc);
        ud = n0 + 0.5*fac*(5*cos(inc)^2-1) + 0.5*fac*(3*cos(inc)^2-1);
        T = sh.P*sh.S;
        for p = 0:sh.P-1
            if ~isempty(sh.ltan), raan = deg2rad((sh.ltan(p+1)-12)*15);
            else, raan = deg2rad(sh.span)*p/sh.P; end
            for s = 0:sh.S-1
                u = mod(2*pi*s/sh.S + 2*pi*sh.F*p/T, 2*pi);
                el.a(end+1,1)=a; el.inc(end+1,1)=inc; el.raan0(end+1,1)=raan; el.u0(end+1,1)=u;
                el.shell(end+1,1)=si-1; el.plane(end+1,1)=gp; el.slot(end+1,1)=s;
                el.raan_dot(end+1,1)=rd; el.u_dot(end+1,1)=ud;
            end
            gp = gp + 1;
        end
    end
end
