function ok = run_tests()
% RUN_TESTS  Closed-form checks + cross-validation of the MATLAB engine against the Python reference results
%   (python/results/eval_proposed_*.json). Prints PASS/FAIL per check; returns true if all pass.
    here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'..','src')));
    cfg = vp_config(); c = cfg.const; nfail = 0; ntest = 0;
    fprintf('--- closed-form checks ---\n');
    r = c.Re+1250; e = deg2rad(10); d = sqrt(r^2-(c.Re*cos(e))^2)-c.Re*sin(e);
    chk('slant range 1250 km @10 deg = 3220 km (Vyomic figure)', abs(d-3220)<5, sprintf('%.1f km',d));
    chk('SSO inclination @1250 km = 100.66 deg', abs(vp_sso_inc(1250,c)-100.665)<0.01, sprintf('%.3f',vp_sso_inc(1250,c)));
    elw = vp_build(struct('name','w','P',12,'S',14,'h',1250,'inc',70,'F',3,'span',360,'ltan',[]),c);
    g = vp_grid(10,36); t = 0:400:48*3600; w = vp_weights(g); gm = ~g.india;
    for mk = [10 15]
        rr = vp_eval(elw,g.lat,g.lon,t,mk,c,struct('dop',false,'doppler',false)); m = double(mean(rr.nvis(gm,:),2))'*w(gm)/sum(w(gm));
        lam = pi/2-deg2rad(mk)-asin(c.Re/r*cosd(mk)); th = 168*(1-cos(lam))/2;
        chk(sprintf('area-weighted mean Nvis = N x cap fraction @%d deg', mk), abs(m-th)/th<0.02, sprintf('sim %.2f, theory %.2f',m,th));
    end
    fprintf('--- model checks ---\n');
    [~, life] = vp_disposal(c, cfg.sat.B, true); L = life(450,1250,1);
    chk('450x1250 km decays in 15-35 yr (old code wrongly assumed <5 yr)', L>15 && L<35, sprintf('%.1f yr',L));
    el = vp_build(cfg.proposed,c); sp = vp_separation(el,0.25,2);
    chk('proposed design: no pair < 10 km, intra-shell > 100 km (6 h scan)', sp.n_lt10==0 && sp.min_intra>100, sprintf('intra %.1f km, inter %.1f km',sp.min_intra,sp.min_inter));
    bad = vp_build(struct('name','L','P',4,'S',10,'h',1370,'inc',25,'F',2,'span',360,'ltan',[]),c); sb = vp_separation(bad,0.25,2);
    chk('LOW shell with F=2 is flagged as colliding', sb.min_all<1, sprintf('min %.3g km',sb.min_all));
    R = vp_isl(el,cfg.proposed,0:1800:3600,'3fixed+1',cfg);
    chk('3 fixed + 1 temporary ISL reaches 100% of sats from ONE GS', min(R.reach)==1, sprintf('%.1f%%',100*min(R.reach)));
    R2 = vp_isl(el,cfg.proposed,0:1800:3600,'2fixed',cfg);
    chk('2-fixed ring alone cannot (planes disconnected)', min(R2.reach)<0.5, sprintf('%.1f%%',100*min(R2.reach)));
    fprintf('--- constellation config files (JSON) ---\n');
    cdir = fullfile(here,'..','..','web','constellations'); tmp = [tempname '.json'];
    cases = {'GPS', '{"shells":[{"planes":6,"sats_per_plane":4,"altitude_km":20180,"inclination_deg":55,"phasing":1}]}', cfg.gps; ...
             'NavIC', '{"shells":[{"altitude_km":35786,"inclination_deg":0,"satellites":[{"raan_deg":0,"arg_lat_deg":32.5},{"raan_deg":0,"arg_lat_deg":83},{"raan_deg":0,"arg_lat_deg":131.5}]},{"altitude_km":35786,"inclination_deg":29,"satellites":[{"raan_deg":55,"arg_lat_deg":0},{"raan_deg":325,"arg_lat_deg":90},{"raan_deg":21.75,"arg_lat_deg":90},{"raan_deg":291.75,"arg_lat_deg":180}]}]}', cfg.navic; ...
             'TRISHELL', '{"shells":[{"planes":3,"sats_per_plane":18,"altitude_km":1430,"inclination_deg":"sso","raan_span_deg":180,"ltan_hours":[6,10,14]},{"planes":8,"sats_per_plane":16,"altitude_km":1400,"inclination_deg":55,"phasing":3},{"planes":4,"sats_per_plane":10,"altitude_km":1370,"inclination_deg":25}]}', cfg.proposed};
    for i = 1:size(cases,1)
        fid = fopen(tmp,'w'); fprintf(fid,'%s',cases{i,2}); fclose(fid);
        A = vp_build(vp_load_config(tmp),c); B = vp_build(cases{i,3},c); d = 0;
        for f = {'a','inc','raan0','u0','raan_dot','u_dot'}, d = max(d,max(abs(A.(f{1})-B.(f{1})))); end
        chk(sprintf('JSON config for %s reproduces the built-in (%d sats)',cases{i,1},numel(B.a)), numel(A.a)==numel(B.a) && d<1e-12, sprintf('max diff %.1e',d));
    end
    addpath(fullfile(here,'..')); S1 = evalc('run_config(''builtin:gps+galileo'',''masks'',10,''quick'',true)'); chk('run_config combines built-ins with + (48 sats)', contains(S1,'48 satellites'), '');
    ov = false; try, evalc('run_config(''builtin:gps+gps_current'',''quick'',true)'); catch, ov = true; end, chk('overlapping variants of one system are rejected (gps+gps_current)', ov, '');
    delete(tmp); T0 = vp_build(vp_load_config(fullfile(cdir,'_template.json')),c); chk('template.json loads (80 sats)', numel(T0.a)==80, '');
    bad = false; try, vp_load_config(fullfile(cdir,'README.md')); catch, bad = true; end
    chk('invalid config is rejected with an error', bad, '');
    fprintf('--- cross-validation vs Python reference ---\n');
    for nm = {'gps','navic','galileo','glonass','beidou','qzss','iridium','qzss_7','qzss_11','gps_current','glonass_current','galileo_current','beidou_current','navic_current','qzss_current','trishell_p1','trishell_p2','trishell_p3'}
        J = jsondecode(fileread(fullfile(here,'..','..','python','results',sprintf('eval_%s_10.json',nm{1})))); if endsWith(nm{1},'_current'), shs = vp_load_config(fullfile(here,'..','..','data','current',[nm{1}(1:end-8) '.json'])); else, shs = cfg.(nm{1}); end, e2 = vp_build(shs,c);
        g2 = vp_grid(6,48); w2 = vp_weights(g2); r2 = vp_eval(e2,g2.lat,g2.lon,0:180:86400-180,10,c); r2.avail = double(r2.nvis>=4 & r2.pdop<=6);
        for z = {'core','global'}, m = vp_zone(g2,z{1}); s = vp_stats(r2.nvis,w2,m,'nvis'); a = vp_stats(r2.avail,w2,m); Z = J.zones.(z{1});
            chk(sprintf('%s mask 10 %-6s Nvis mean/min/avail', upper(nm{1}), z{1}), abs(s.mean-Z.nvis.mean)<0.02 && s.min==Z.nvis.min && abs(100*a.mean-Z.avail.pct)<0.2, sprintf('ML %.2f/%d/%.2f  PY %.2f/%d/%.2f',s.mean,s.min,100*a.mean,Z.nvis.mean,Z.nvis.min,Z.avail.pct));
        end
    end

    g = vp_grid(6,48); w = vp_weights(g); t = 0:180:86400-180;
    for mk = [10 15]
        J = jsondecode(fileread(fullfile(here,'..','..','python','results',sprintf('eval_proposed_%d.json',mk))));
        r = vp_eval(el,g.lat,g.lon,t,mk,c); r.avail = double(r.nvis>=4 & r.pdop<=6);
        for z = {'core','ext','global','india'}
            m = vp_zone(g,z{1}); s = vp_stats(r.nvis,w,m,'nvis'); a = vp_stats(r.avail,w,m); p = vp_stats(r.pdop,w,m); dd = vp_stats(r.maxdop,w,m); Z = J.zones.(z{1});
            chk(sprintf('mask %2d %-6s Nvis mean/min/%%>=4', mk,z{1}), abs(s.mean-Z.nvis.mean)<0.02 && s.min==Z.nvis.min && abs(s.pct_ge4-Z.nvis.pct_ge4)<0.05, sprintf('ML %.2f/%d/%.2f  PY %.2f/%d/%.2f',s.mean,s.min,s.pct_ge4,Z.nvis.mean,Z.nvis.min,Z.nvis.pct_ge4));
            chk(sprintf('mask %2d %-6s PDOP95/avail/maxDoppler', mk,z{1}), abs(p.p95-Z.pdop.p95)<0.02*max(1,Z.pdop.p95) && abs(100*a.mean-Z.avail.pct)<0.2 && abs(dd.max-Z.maxdop.max)<50, sprintf('ML %.2f/%.2f/%.0f  PY %.2f/%.2f/%.0f',p.p95,100*a.mean,dd.max,Z.pdop.p95,Z.avail.pct,Z.maxdop.max));
        end
    end
    fprintf('\n%s: %d/%d passed\n', ternary(nfail==0,'ALL TESTS PASSED','SOME TESTS FAILED'), ntest-nfail, ntest); ok = nfail==0;
    function chk(name,cond,info)
        ntest = ntest+1; if ~cond, nfail = nfail+1; end
        fprintf('%s  %s  [%s]\n', ternary(cond,'PASS','FAIL'), name, info);
    end
end
function s = ternary(c,a,b), if c, s = a; else, s = b; end, end
