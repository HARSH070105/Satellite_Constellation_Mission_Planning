function T = compare_architectures(varargin)
% COMPARE_ARCHITECTURES  Head-to-head: TRISHELL (222 + 28 spares) vs Vyomic 244-sat (10x10 + 12x12 @1250 km) vs Xona 258.
%   Vyomic's inclinations are 38 deg (10x10) and 65 deg (12x12); phasing is not given (F=1 assumed). A sweep is evaluated for sensitivity and the given pair is reported
%   (the inclinations 38 deg / 65 deg are given); the sweep shows sensitivity to the unknown phasing/inclination.
%   T = compare_architectures()            full sweep (~3 min)      compare_architectures('quick',true)  3x3 sweep
%   Outputs: console tables, docs/figures/08_architecture_comparison.png, docs/results/architecture_comparison.csv
    p = inputParser; addParameter(p,'quick',false); addParameter(p,'figs',true); parse(p,varargin{:});
    here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'src')));
    cfg = vp_config(); c = cfg.const; g = vp_grid(6,48); w = vp_weights(g); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt; masks = [10 12.5 15];
    if p.Results.quick, incs = [38 65 87]; else, incs = [38 55 65 87]; end   % 38 / 65 = Vyomic values given; others = sensitivity
    ev = @(shells,mk) deal_eval(shells,mk);
    function r = deal_eval(shells,mk)
        r = vp_eval(vp_build(shells,c),g.lat,g.lon,t,mk,c); r.avail = double(r.nvis>=4 & r.pdop<=cfg.sim.pdop_max);
    end
    %% 1. Vyomic inclination sweep (score = core availability @15 deg, then @10 deg)
    fprintf('\n=== Vyomic 244 (10x10 + 12x12 @1250 km): inclination sweep (given: 38/65; others = sensitivity) ===\n incA  incB | core avail%% @10  @15 | core mean Nvis @15 | core min @15\n');
    zc = vp_zone(g,'core'); S = []; k = 0;
    for ia = incs
        for ib = incs
            sh = vyomic_shells(cfg,ia,ib); a10 = deal_eval(sh,10); a15 = deal_eval(sh,15);
            av10 = 100*vp_stats(a10.avail,w,zc).mean; s15 = vp_stats(a15.nvis,w,zc); av15 = 100*vp_stats(a15.avail,w,zc).mean; k = k+1;
            S(k,:) = [ia ib av10 av15 s15.mean s15.min]; fprintf('  %3d   %3d |     %6.1f  %6.1f |        %5.2f        |   %d\n',S(k,:)); %#ok<AGROW>
        end
    end
    best = S(S(:,1)==cfg.vyomic_best(1) & S(:,2)==cfg.vyomic_best(2),:);   % the GIVEN pair
    fprintf(' GIVEN pair: incA=%d incB=%d (core availability %.1f%% @15, %.1f%% @10).  Sensitivity range over sweep @15: %.1f%% .. %.1f%%\n',best(1),best(2),best(4),best(3),min(S(:,4)),max(S(:,4)));
    %% 2. Three-way comparison
    arch = struct('name',{'TRISHELL','Vyomic 244 (38/65 deg)','Xona 258','Baseline-200'}, 'shells',{cfg.proposed, vyomic_shells(cfg,best(1),best(2)), cfg.xona, cfg.old200}, ...
                  'sats',{222,244,258,200}, 'total',{250,244,258,200});
    zones = {'core','ext','global','polar','india'}; rows = {}; R = cell(numel(arch),numel(masks));
    fprintf('\n=== Head-to-head (24 h, area-weighted; availability = N>=4 & PDOP<=6) ===\n');
    fprintf('%-24s mask | zone   Nvis mean  min  %%>=4  | PDOP p95  avail%% | maxDoppler kHz  rate Hz/s\n','architecture');
    for i = 1:numel(arch)
        for j = 1:numel(masks)
            r = deal_eval(arch(i).shells,masks(j)); R{i,j} = r;
            for z = zones
                m = vp_zone(g,z{1}); s = vp_stats(r.nvis,w,m,'nvis'); pp = vp_stats(r.pdop,w,m); a = vp_stats(r.avail,w,m); d = vp_stats(r.maxdop,w,m); dd = vp_stats(r.maxdopdot,w,m);
                fprintf('%-24s %4.1f | %-6s %8.2f %4d %7.2f | %8.2f %7.1f | %8.1f %10.0f\n',arch(i).name,masks(j),z{1},s.mean,s.min,s.pct_ge4,pp.p95,100*a.mean,d.max/1e3,dd.max);
                hh = vp_stats(r.hdop,w,m); vv = vp_stats(r.vdop,w,m); rows(end+1,:) = {arch(i).name,arch(i).sats,masks(j),z{1},s.mean,s.min,s.pct_ge4,pp.p95,100*a.mean,d.max/1e3,dd.max,hh.p95,1.7308*hh.p95*cfg.uere_m,vv.p95}; %#ok<AGROW>
            end
        end
    end
    T = cell2table(rows,'VariableNames',{'architecture','operational_sats','mask_deg','zone','nvis_mean','nvis_min','pct_time_ge4','pdop_p95','availability_pct','max_doppler_kHz','max_doppler_rate_Hz_s','hdop_p95','hpe95_m','vdop_p95'});
    %% 3. efficiency + safety
    fprintf('\n=== Efficiency (core availability @15 deg per satellite) and collision safety (1-day pair scan) ===\n');
    for i = 1:numel(arch)
        a = 100*vp_stats(R{i,3}.avail,w,zc).mean; el = vp_build(arch(i).shells,c); sp = vp_separation(el,1,2);
        fprintf('%-24s  %3d sats | availability %.1f%%  -> %.3f %%/sat | min separation %.1f km (intra %.1f, inter %.1f) | pairs <10 km: %d\n',arch(i).name,arch(i).sats,a,a/arch(i).sats,sp.min_all,sp.min_intra,sp.min_inter,sp.n_lt10);
    end
    docs = fullfile(here,'..','docs'); if ~exist(fullfile(docs,'results'),'dir'), mkdir(fullfile(docs,'results')); end
    if nargout == 0, Tsave = T; else, Tsave = T; end
    writetable(Tsave,fullfile(docs,'results','architecture_comparison.csv')); writetable(array2table(S,'VariableNames',{'incA','incB','avail10','avail15','mean15','min15'}),fullfile(docs,'results','vyomic_inclination_sweep.csv'));
    if ~p.Results.figs, return; end
    if nargout == 0, clear T; end  % avoid dumping the table to the console
    %% 4. figure
    col = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.93 0.69 0.13; 0.49 0.18 0.56]; gm = ~g.india; edges = -90:10:90; ctr = (edges(1:end-1)+edges(2:end))/2;
    f = figure('Color','w','Position',[50 50 1500 850],'Visible','off'); k = 0; yl = {'Mean visible sats','Min visible sats','Availability % (N≥4 & PDOP≤6)'};
    for mj = [1 3]
        for metric = 1:3
            k = k+1; subplot(2,3,k); hold on;
            for i = 1:numel(arch)
                rr = R{i,mj}; v = zeros(size(ctr));
                for b = 1:numel(ctr), m = gm & g.lat>=edges(b) & g.lat<edges(b+1); X = double(rr.nvis(m,:)); A = rr.avail(m,:);
                    if metric==1, v(b)=mean(X(:)); elseif metric==2, v(b)=min(X(:)); else, v(b)=100*mean(A(:)); end, end
                plot(ctr,v,'-o','Color',col(i,:),'LineWidth',1.8,'MarkerSize',5,'MarkerFaceColor',col(i,:));
            end
            grid on; xline([-20 55],'k:'); xlim([-90 90]); xlabel('Latitude [deg]'); ylabel(yl{metric}); title(sprintf('Elevation mask %g°',masks(mj)),'FontWeight','bold');
            if k==3, legend({arch.name},'Location','southwest','FontSize',9); end
        end
    end
    sgtitle(sprintf('TRISHELL (222+28 spares) vs Vyomic 244 (inc %d°/%d°) vs Xona 258 — dotted = 20°S / 55°N design band',best(1),best(2)),'FontWeight','bold');
    figdir = fullfile(docs,'figures'); if ~exist(figdir,'dir'), mkdir(figdir); end
    exportgraphics(f,fullfile(figdir,'08_architecture_comparison.png'),'Resolution',200); close(f);
end

function sh = vyomic_shells(cfg,ia,ib)
% Vyomic: 10 planes x 10 sats + 12 planes x 12 sats, both @1250 km (inclinations assumed; phasing F=1).
    sh = [cfg.vyomic_a(ia); cfg.vyomic_b(ib)];
end
