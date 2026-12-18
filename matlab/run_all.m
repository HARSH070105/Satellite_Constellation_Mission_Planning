% RUN_ALL  TRISHELL: full MATLAB analysis (coverage, comparisons, altitude trade, disposal, safety, ISL, spares, phasing).
%   Toolbox-free (uses base-MATLAB graph/distances/pageinv). Run time ~ 10-15 min. Figures -> figures/.
clear; clc; close all; here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'src')));
figdir = fullfile(here,'..','docs','figures'); if ~exist(figdir,'dir'), mkdir(figdir); end
cfg = vp_config(); c = cfg.const; g = vp_grid(6,48); w = vp_weights(g); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt;
cons = struct('name',{'TRISHELL','Old Baseline-200','Vyomic 244 (38/65 deg)','Xona 258'}, ...
  'shells',{cfg.proposed, cfg.old200, cfg.vyomic_244(cfg.vyomic_best(1),cfg.vyomic_best(2)), cfg.xona});
masks = [10 15]; zones = {'core','ext','global','india'}; RES = struct();
fprintf('\n=== 1. Coverage / DOP / Doppler comparison (24 h, 3-min epochs, area-weighted) ===\n');
for ci = 1:numel(cons)
    el = vp_build(cons(ci).shells,c);
    for mk = masks
        r = vp_eval(el,g.lat,g.lon,t,mk,c); r.avail = double(r.nvis>=4 & r.pdop<=cfg.sim.pdop_max);
        RES(ci).el = el; RES(ci).(sprintf('m%d',mk)) = r;
        fprintf('%-16s N=%3d mask %2d |', cons(ci).name, numel(el.a), mk);
        for z = zones
            m = vp_zone(g,z{1}); s = vp_stats(r.nvis,w,m,'nvis'); a = vp_stats(r.avail,w,m); p = vp_stats(r.pdop,w,m);
            fprintf(' %s: mean %.2f min %d >=4 %.2f%% PDOP95 %.2f avail %.1f%% |', z{1}, s.mean, s.min, s.pct_ge4, p.p95, 100*a.mean);
        end
        d = vp_stats(r.maxdop,w,vp_zone(g,'core')); dd = vp_stats(r.maxdopdot,w,vp_zone(g,'core'));
        fprintf(' maxDoppler %.1f kHz, max rate %.0f Hz/s\n', d.max/1e3, dd.max);
    end
end

fprintf('\n=== 2. TRISHELL: statistics by Time / Latitude / Longitude (mask 15) ===\n');
r = RES(1).m15; el = RES(1).el; lat = g.lat; gm = ~g.india;
edges = -90:10:90; fprintf(' lat band : mean/min Nvis, PDOP95, avail%%\n');
for b = 1:numel(edges)-1
    m = gm & lat>=edges(b) & lat<edges(b+1); X = double(r.nvis(m,:)); P = r.pdop(m,:); A = r.avail(m,:);
    fprintf('  %+4d..%+4d : %.1f / %d, %.1f, %.1f\n', edges(b),edges(b+1),mean(X(:)),min(X(:)),prctile_(P(:),95),100*mean(A(:)));
end
le = -180:30:180; core = vp_zone(g,'core'); fprintf(' lon band (core) mean/min Nvis: ');
for b = 1:numel(le)-1, m = core & g.lon>=le(b) & g.lon<le(b+1); X = double(r.nvis(m,:)); fprintf('%.1f/%d ', mean(X(:)), min(X(:))); end, fprintf('\n');
nh = round(3600/cfg.sim.dt); fprintf(' hourly min Nvis (core): '); for h = 0:23, X = double(r.nvis(core,h*nh+(1:nh))); fprintf('%d ',min(X(:))); end, fprintf('\n');

fprintf('\n=== 3. Altitude trade (same 222 sats, all shells shifted; mask 15) ===\n');
ALT = [1000 1100 1250 1400 1500]; AV = zeros(numel(ALT),6);
for i = 1:numel(ALT)
    sh = cfg.proposed; dh = ALT(i)-1400; for q = 1:numel(sh), sh(q).h = sh(q).h+dh; end
    e2 = vp_build(sh,c); r2 = vp_eval(e2,g.lat,g.lon,t,15,c); r2.avail = double(r2.nvis>=4 & r2.pdop<=6);
    m = vp_zone(g,'core'); s = vp_stats(r2.nvis,w,m,'nvis'); a = vp_stats(r2.avail,w,m); d = vp_stats(r2.maxdop,w,m); dd = vp_stats(r2.maxdopdot,w,m);
    AV(i,:) = [ALT(i) s.mean s.min 100*a.mean d.max/1e3 dd.max];
    fprintf('  h_mid=%4d: core mean Nvis %.2f min %d PDOP<=6 avail %.1f%% maxDoppler %.1f kHz rate %.0f Hz/s\n',AV(i,:));
end

fprintf('\n=== 4. Disposal / deorbit trade ===\n'); [DSP, lifefn] = vp_disposal(c, cfg.sat.B);
fprintf('  (old code assumed a 450 km perigee gives <5 yr decay; integrator says 450x1250 km takes %.1f yr, B=%g)\n', lifefn(450,1250,1), cfg.sat.B);

fprintf('\n=== 5. Collision safety: 1-day pair scan ===\n');
for ci = [1 3 4]
    s = vp_separation(RES(ci).el,1,2); fprintf('  %-12s min %.1f km | intra-shell %.1f | inter-shell %.1f | pairs <10/25/50 km: %d/%d/%d\n',cons(ci).name,s.min_all,s.min_intra,s.min_inter,s.n_lt10,s.n_lt25,s.n_lt50);
end

fprintf('\n=== 6. RF ISL: 1 ground station -> all satellites (Bengaluru), range limit %d km ===\n', cfg.isl.rmax);
te = 0:900:6*3600-900; topos = {'2fixed','3fixed','3fixed+1','4fixed'}; ISL = struct();
for i = 1:numel(topos)
    R = vp_isl(RES(1).el, cfg.proposed, te, topos{i}, cfg); ISL.(matlab.lang.makeValidName(topos{i})) = R;
    fprintf('  %-9s reach min %.1f%% | hops max %d (mean of max %.2f, mean %.2f) | worst path delay %.1f ms | temp links/epoch %.0f | fixed-link uptime %.1f%%\n', ...
        topos{i},100*min(R.reach),max(R.hop_max),mean(R.hop_max),mean(R.hop_mean),max(R.ms_max),mean(R.n_dyn),mean(R.fixed_up));
end
lam = c.c*1e3/(cfg.isl.f_GHz*1e9); fspl = 20*log10(4*pi*cfg.isl.rmax*1e3/lam); cn0 = 10*log10(cfg.isl.Pt_W)+2*cfg.isl.G_dBi-fspl-2-10*log10(1.38e-23*350);
fprintf('  Ka-band %.0f GHz link @%d km: FSPL %.1f dB, C/N0 %.1f dB-Hz -> %.1f Mbps at Eb/N0=6 dB\n', cfg.isl.f_GHz,cfg.isl.rmax,fspl,cn0,10^((cn0-6)/10)/1e6);
fprintf('  Minimum links for 1 GS to reach all T=%d sats = T = %d (spanning tree over T+1 nodes), of which k=GS uplinks (>= %d visible).\n', numel(RES(1).el.a), numel(RES(1).el.a), min(ISL.x3fixed_1.n_gs));

fprintf('\n=== 7. Spares / failure resilience ===\n'); SP = vp_spares(RES(1).el,g,c,cfg);

fprintf('\n=== 8. Phased deployment (one launch per plane) ===\n'); PH = vp_phasing(RES(1).el,g,c,0:300:24*3600-300);

vp_figures(cfg,g,RES,cons,AV,DSP,ISL,PH,SP,figdir);
save(fullfile(here,'results.mat'),'AV','DSP','ISL','SP','PH');
fprintf('\nDone. Figures in %s\n', figdir);
function p = prctile_(x,q), x = sort(x(~isnan(x))); p = x(max(1,ceil(q/100*numel(x)))); end
