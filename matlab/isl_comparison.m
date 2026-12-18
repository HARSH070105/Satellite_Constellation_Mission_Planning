function T = isl_comparison(varargin)
% ISL_COMPARISON  The same ISL topologies (2 fixed / 3 fixed / 3 fixed + 1 temporary / 4 fixed) on TRISHELL, Vyomic 244,
%   Xona 258 and Baseline-200, one single-beam Bengaluru ground station.  Writes docs/results/isl_comparison.csv and
%   docs/figures/14_isl_comparison.png (4-fixed hop grid for TRISHELL, reachability and worst-case hops for all constellations).
    here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'src'))); cfg = vp_config(); c = cfg.const;
    cons = struct('name',{'TRISHELL','Vyomic 244','Xona 258','Baseline-200'},'shells',{cfg.proposed, cfg.vyomic_244(cfg.vyomic_best(1),cfg.vyomic_best(2)), cfg.xona, cfg.old200});
    topo = {'2fixed','3fixed','3fixed+1','4fixed'}; te = 0:1800:6*3600-1800; rows = {}; REACH = zeros(4,4); HOPS = zeros(4,4); ISLS = cell(4,1); ELS = cell(4,1);
    fprintf('\n%-14s %-10s | reach min%% (↑) | worst hops (↓) | worst delay ms (↓) | update time, 1 gateway [s] (↓) | no-ISL update [h] (↓)\n','constellation','topology');
    for i = 1:numel(cons)
        el = vp_build(cons(i).shells,c); ELS{i} = el; ISL = struct();
        for j = 1:4
            R = vp_isl(el,cons(i).shells,te,topo{j},cfg); ISL.(matlab.lang.makeValidName(topo{j})) = R; REACH(i,j) = 100*min(R.reach); HOPS(i,j) = max(R.hop_max);
        end
        ISLS{i} = ISL; S = vp_isl_sched(el,ISL,cfg);
        for j = 1:4
            R = ISL.(matlab.lang.makeValidName(topo{j}));
            fprintf('%-14s %-10s | %8.1f | %8d | %8.1f | %10.0f | %8.1f\n',cons(i).name,topo{j},100*min(R.reach),max(R.hop_max),max(R.ms_max),S.t_done(j,1),S.direct_all_s/3600);
            rows(end+1,:) = {cons(i).name,topo{j},numel(el.a),100*min(R.reach),max(R.hop_max),max(R.ms_max),S.t_done(j,1),S.reach(j),S.direct_all_s/3600}; %#ok<AGROW>
        end
    end
    T = cell2table(rows,'VariableNames',{'constellation','topology','sats','reach_min_pct','worst_hops','worst_delay_ms','update_time_1gw_s','reach_epoch1_pct','no_isl_update_h'});
    docs = fullfile(here,'..','docs'); if ~exist(fullfile(docs,'results'),'dir'), mkdir(fullfile(docs,'results')); end, writetable(T,fullfile(docs,'results','isl_comparison.csv'));
    %% figure
    bg = [0.06 0.08 0.12]; f = figure('Color',bg,'Position',[40 60 1600 560],'Visible','off'); colA = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.93 0.69 0.13; 0.49 0.18 0.56];
    el = ELS{1}; sn = ISLS{1}.x4fixed.snap; N = numel(el.a); G = graph(sn.efix(:,1)+1,sn.efix(:,2)+1,[],N); vis = sn.vis(:);
    reachN = arrayfun(@(v) sum(isfinite(distances(G,v))),vis); [~,qb] = max(reachN); root = vis(qb); hop = distances(G,root)'+1; hop = hop(:);
    P = max(el.plane)+1; Smax = max(arrayfun(@(s) s.S, cfg.proposed)); HG = nan(Smax,P); for k = 1:N, HG(el.slot(k)+1,el.plane(k)+1) = hop(k); end
    ax = axes('Parent',f,'Position',[0.05 0.16 0.34 0.70]); fin = isfinite(HG); mh = max(HG(fin)); H2 = HG; H2(~isfinite(H2) & ~isnan(HG)) = NaN; imh = imagesc(ax,1:P,1:Smax,H2); set(imh,'AlphaData',isfinite(H2)); set(ax,'YDir','normal','Color',[0.35 0.07 0.07],'XColor','w','YColor','w'); colormap(ax,turbo(mh)); clim(ax,[1 mh]); cb = colorbar(ax); cb.Color = 'w'; cb.Label.String = 'Hops from gateway ↓'; cb.Label.Color = 'w'; hold(ax,'on');
    for pp = 1:P, for s = 1:Smax, if isfinite(H2(s,pp)), text(ax,pp,s,sprintf('%d',H2(s,pp)),'HorizontalAlignment','center','Color','w','FontSize',7,'FontWeight','bold'); elseif ~isnan(HG(s,pp)), text(ax,pp,s,'×','HorizontalAlignment','center','Color',[1 0.7 0.7],'FontSize',9); end, end, end
    plot(ax,el.plane(root)+1,el.slot(root)+1,'wp','MarkerSize',14,'MarkerFaceColor',[1 .9 .1],'MarkerEdgeColor','k'); xticks(ax,1:P); yticks(ax,1:2:Smax); xlabel(ax,'Orbital plane (SSO 1–3 | MID 4–11 | LOW 12–15)'); ylabel(ax,'Satellite index in plane');
    title(ax,sprintf('TRISHELL, 4 fixed links only, one gateway: %.0f%% reachable (× = unreachable)',100*mean(isfinite(hop))),'Color','w','FontWeight','bold','FontSize',10);
    lab = {'2 fixed','3 fixed','3 fixed + 1 temp','4 fixed'}; cb4 = [0.35 0.8 1; 0.55 0.9 0.4; 1 0.55 0.2; 0.8 0.5 1];
    ax = axes('Parent',f,'Position',[0.46 0.16 0.24 0.70]); set(ax,'Color',[0.06 0.09 0.14],'XColor','w','YColor','w'); hold(ax,'on'); b = bar(ax,REACH); for q = 1:4, b(q).FaceColor = cb4(q,:); end
    set(ax,'XTick',1:4,'XTickLabel',{cons.name}); ylim(ax,[0 135]); ylabel(ax,'Minimum % of satellites reachable from 1 GS  ↑'); grid(ax,'on'); set(ax,'GridColor',[0.3 0.38 0.48],'GridAlpha',0.4); title(ax,'Reachability by topology and constellation','Color','w','FontWeight','bold','FontSize',10); legend(ax,lab,'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5],'Location','north','NumColumns',2,'FontSize',8);
    ax = axes('Parent',f,'Position',[0.75 0.16 0.23 0.70]); set(ax,'Color',[0.06 0.09 0.14],'XColor','w','YColor','w'); hold(ax,'on'); b = bar(ax,HOPS); for q = 1:4, b(q).FaceColor = cb4(q,:); end
    set(ax,'XTick',1:4,'XTickLabel',{cons.name}); ylabel(ax,'Worst-case hops over reachable sats  ↓'); grid(ax,'on'); set(ax,'GridColor',[0.3 0.38 0.48],'GridAlpha',0.4); title(ax,'Worst-case path depth','Color','w','FontWeight','bold','FontSize',10);
    exportgraphics(f,fullfile(docs,'figures','14_isl_comparison.png'),'Resolution',200,'BackgroundColor',bg); close(f);
    if nargout == 0, clear T; end
end
