function run_demo(varargin)
% RUN_DEMO  ONE file: (1) tests, (2) full FoM report, (3) saves the dashboard figures, (4) opens the interactive explorer.
%   run_demo                    tests + report + figures (-> matlab/figures) + interactive explorer
%   run_demo('gui',false)       no explorer (CI / headless)      run_demo('figures',false)   skip figure export
%   run_demo('compare',true)    + architecture comparison vs Vyomic 244 and Xona 258 (compare_architectures)
%   run_demo('full',true)       + the complete study (run_all: phasing, spares, safety; ~10-15 min, figures -> docs/figures)
    p = inputParser; addParameter(p,'gui',true); addParameter(p,'full',false); addParameter(p,'compare',false); addParameter(p,'figures',true); parse(p,varargin{:});
    here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'src'))); addpath(fullfile(here,'tests'));
    fprintf('\n================ TRISHELL : 1/4 tests ================\n'); ok = run_tests();
    cfg = vp_config(); c = cfg.const; g = vp_grid(6,48); w = vp_weights(g); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt;
    cons = struct('name',{'TRISHELL','Baseline-200 (old)','Vyomic 244 (38/65 deg)','Xona 258'}, ...
        'shells',{cfg.proposed, cfg.old200, cfg.vyomic_244(cfg.vyomic_best(1),cfg.vyomic_best(2)), cfg.xona});
    fprintf('\n================ TRISHELL : 2/4 figures of merit (24 h, 3-min epochs, area-weighted) ================\n'); tic
    RES = struct(); fprintf('%-24s mask | core: mean  min  %%>=4  PDOP95  avail%%(↑) | India: mean min %%>=4 | maxDoppler[kHz]  rate[Hz/s] (↓)\n','constellation');
    for i = 1:numel(cons)
        RES(i).el = vp_build(cons(i).shells,c);
        for mk = [10 15]
            r = vp_eval(RES(i).el,g.lat,g.lon,t,mk,c); r.avail = double(r.nvis>=4 & r.pdop<=cfg.sim.pdop_max); RES(i).(sprintf('m%d',mk)) = r;
            mc = vp_zone(g,'core'); mi = vp_zone(g,'india'); sc = vp_stats(r.nvis,w,mc,'nvis'); si = vp_stats(r.nvis,w,mi,'nvis'); pc = vp_stats(r.pdop,w,mc); ac = vp_stats(r.avail,w,mc); dd = vp_stats(r.maxdop,w,mc); dr = vp_stats(r.maxdopdot,w,mc);
            fprintf('%-24s %3d  | %10.2f %4d %6.2f %7.2f %7.1f | %8.2f %4d %6.1f | %9.1f %12.0f\n', cons(i).name, mk, sc.mean, sc.min, sc.pct_ge4, pc.p95, 100*ac.mean, si.mean, si.min, si.pct_ge4, dd.max/1e3, dr.max);
        end
    end
    vp_report(cfg,g,w,RES(1).m10,10,'TRISHELL'); vp_report(cfg,g,w,RES(1).m15,15,'TRISHELL');
    if p.Results.figures
        fprintf('\n================ TRISHELL : 3/4 saving figures ================\n');
        figdir = fullfile(here,'figures'); if ~exist(figdir,'dir'), mkdir(figdir); end
        ALT = [1000 1100 1250 1400 1500]; AV = zeros(numel(ALT),6);
        for i = 1:numel(ALT)
            sh = cfg.proposed; for q = 1:numel(sh), sh(q).h = sh(q).h + ALT(i) - 1400; end
            r2 = vp_eval(vp_build(sh,c),g.lat,g.lon,t,15,c); r2.avail = double(r2.nvis>=4 & r2.pdop<=6); m = vp_zone(g,'core');
            s = vp_stats(r2.nvis,w,m,'nvis'); a = vp_stats(r2.avail,w,m); d = vp_stats(r2.maxdop,w,m); dd = vp_stats(r2.maxdopdot,w,m); AV(i,:) = [ALT(i) s.mean s.min 100*a.mean d.max/1e3 dd.max];
        end
        DSP = vp_disposal(c,cfg.sat.B,true); ISL = struct();
        for tp = {'2fixed','3fixed','3fixed+1','4fixed'}, ISL.(matlab.lang.makeValidName(tp{1})) = vp_isl(RES(1).el,cfg.proposed,0,tp{1},cfg); end
        vp_figures(cfg,g,RES,cons,AV,DSP,ISL,[],[],figdir,[1 2 3 4 5 9 10]);
        fprintf('  saved to %s:\n', figdir); d = dir(fullfile(figdir,'*.png')); for k = 1:numel(d), fprintf('    %s\n', d(k).name); end
        fprintf('  (phasing / failure figures 06-07 come from run_demo(''full'',true) or run_all)\n');
    end
    fprintf('  elapsed %.0f s\n', toc);
    if p.Results.compare, fprintf('\n=== architecture comparison (TRISHELL vs Vyomic 244 vs Xona 258) ===\n'); compare_architectures('quick',true); end
    if p.Results.full, fprintf('\n=== full study ===\n'); run(fullfile(here,'run_all.m')); end
    if ~ok, warning('Some tests failed - see above.'); end
    if p.Results.gui
        fprintf('\n================ TRISHELL : 4/4 interactive explorer (close the window to finish) ================\n');
        try
            f = vp_explorer; drawnow; figure(f);
            if ~usejava('desktop'), waitfor(f); end
        catch err, fprintf(2,'Explorer failed to start: %s\n',err.message); rethrow(err);
        end
    end
end
