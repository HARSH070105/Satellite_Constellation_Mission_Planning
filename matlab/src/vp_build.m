function el = vp_build(shells, c)
% VP_BUILD  Per-satellite orbital elements for a struct array of shells (J2 secular rates, circular orbits).
    f = {'a','inc','raan0','u0','shell','plane','slot','raan_dot','u_dot','ecc','argp0','argp_dot'};
    for k = 1:numel(f), el.(f{k}) = []; end
    gp = 0;
    for si = 1:numel(shells)
        sh = shells(si); a = c.Re + sh.h;
        inc_d = sh.inc; if isnan(inc_d), inc_d = vp_sso_inc(sh.h, c); end
        inc = deg2rad(inc_d);
        n0 = sqrt(c.mu/a^3); fac = 1.5*c.J2*(c.Re/a)^2*n0;
        rd = -fac*cos(inc);
        ud = n0 + 0.5*fac*(5*cos(inc)^2-1) + 0.5*fac*(3*cos(inc)^2-1);
        T = sh.P*sh.S; roff = opt(sh,'raan_off'); poff = opt(sh,'phase_off'); cus = opt(sh,'custom'); 
        if ~isempty(cus)      % explicit satellites [raan_deg arg_lat_deg], one per row
            cus(:,end+1:6) = NaN;       % columns: raan_deg, u_deg (= argp + M), ecc, argp_deg, alt_km, inc_deg (NaN = default)
            for q = 1:size(cus,1)
                e = cus(q,3); if isnan(e), e = 0; end, w = cus(q,4); if isnan(w), w = 0; end
                a_i = a; if ~isnan(cus(q,5)), a_i = c.Re + cus(q,5); end, inc_i = inc; if ~isnan(cus(q,6)), inc_i = deg2rad(cus(q,6)); end
                n_i = sqrt(c.mu/a_i^3); p_i = a_i*(1-e^2); f_i = 1.5*c.J2*(c.Re/p_i)^2*n_i; c2 = cos(inc_i)^2;
                rd_i = -f_i*cos(inc_i); wd_i = 0.5*f_i*(5*c2-1); md_i = n_i + 0.5*f_i*sqrt(1-e^2)*(3*c2-1);
                el.a(end+1,1)=a_i; el.inc(end+1,1)=inc_i; el.raan0(end+1,1)=deg2rad(cus(q,1)); el.u0(end+1,1)=mod(deg2rad(cus(q,2)),2*pi);
                el.shell(end+1,1)=si-1; el.plane(end+1,1)=gp; el.slot(end+1,1)=0; el.raan_dot(end+1,1)=rd_i; el.u_dot(end+1,1)=wd_i+md_i;
                el.ecc(end+1,1)=e; el.argp0(end+1,1)=deg2rad(w); el.argp_dot(end+1,1)=wd_i; gp = gp + 1;
            end
            continue
        end
        keep = opt(sh,'keep');
        for p = 0:sh.P-1
            if ~isempty(keep) && ~ismember(p,keep), continue, end
            if ~isempty(sh.ltan), raan = deg2rad((sh.ltan(p+1)-12)*15);
            else, raan = deg2rad(roff + sh.span*p/sh.P); end
            for s = 0:sh.S-1
                u = mod(2*pi*s/sh.S + 2*pi*sh.F*p/T + deg2rad(poff), 2*pi);
                el.a(end+1,1)=a; el.inc(end+1,1)=inc; el.raan0(end+1,1)=raan; el.u0(end+1,1)=u;
                el.shell(end+1,1)=si-1; el.plane(end+1,1)=gp; el.slot(end+1,1)=s;
                el.raan_dot(end+1,1)=rd; el.u_dot(end+1,1)=ud; el.ecc(end+1,1)=0; el.argp0(end+1,1)=0; el.argp_dot(end+1,1)=0;
            end
            gp = gp + 1;
        end
    end
end

function v = opt(sh,f)
    if isfield(sh,f), v = sh.(f); else, if any(strcmp(f,{'custom','keep'})), v = []; else, v = 0; end, end
end
