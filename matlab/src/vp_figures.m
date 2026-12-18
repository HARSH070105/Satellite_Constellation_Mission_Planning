function vp_figures(cfg, g, RES, cons, AV, DSP, ISL, PH, SP, out, which)
% VP_FIGURES  Export the engineering figures (PNG, 200 dpi) in the original dark "mission dashboard" style.
%   which = vector of figure numbers to draw (default all):
%   1 constellation+ground tracks | 2 global FoM maps | 3 statistical bounds (6 panels) | 4 trade dashboard | 5 ISL tree + hop grid
%   6 phased deployment | 7 failure resilience | 9 latitude profiles vs comparison constellations | 10 GS single-beam contact schedule
%   11 side-by-side maps TRISHELL / Vyomic 244 / Xona 258 | 12 rejected alternatives (Baseline-200, Xona) vs TRISHELL | 13 DOP CDFs + HPE bars (3 architectures)
%   15 launch phasing: globe coloured by launch, plane x slot launch map, satellites per launch + India coverage growth
%   Arrows in labels: ↑ higher is better, ↓ lower is better.
    if nargin < 11 || isempty(which), which = [1 2 3 4 5 6 7 9 10 11 12 13 15]; end
    want = @(n) any(which==n);
    c = cfg.const; if ~exist(out,'dir'), mkdir(out); end
    el = RES(1).el; gm = ~g.india; P = max(el.plane)+1; name = cfg.proposed(1).name; ST = vp_stations();
    [coast_lon, coast_lat] = vp_coast(); bg = [0.06 0.08 0.12]; gsLL = [cfg.gs.lat cfg.gs.lon]; tt = 'TRISHELL';
    dk = struct('bg',bg,'ax',[0.04 0.05 0.08],'map',[0.06 0.09 0.14]);

    %% 1. 3D constellation + ground tracks (dark)
    if want(1)
        f = figure('Color',bg,'Position',[40 60 1560 700],'Visible','off');
        ax1 = axes('Parent',f,'Position',[0.01 0.04 0.47 0.88]); set(ax1,'Color',dk.ax,'XColor','w','YColor','w','ZColor','w'); vp_earth(ax1,c.Re,true);
        pc = lines(P); [pos,~] = vp_propagate(el,0,c); S0 = pos(:,:,1); u = linspace(0,2*pi,181);
        for p = 0:P-1
            i = find(el.plane==p,1); a = el.a(i); O = el.raan0(i); ci = cos(el.inc(i)); si = sin(el.inc(i));
            plot3(ax1, a*(cos(O)*cos(u)-sin(O)*sin(u)*ci), a*(sin(O)*cos(u)+cos(O)*sin(u)*ci), a*sin(u)*si,'-','Color',[pc(p+1,:) 0.45],'LineWidth',1.1);
            m = el.plane==p; scatter3(ax1,S0(m,1),S0(m,2),S0(m,3),38,pc(p+1,:),'filled','MarkerEdgeColor','w','LineWidth',0.4);
        end
        [up,~,~] = vp_userframe(gsLL(1),gsLL(2)); gsp = c.Re*up; d = S0-gsp; rg = sqrt(sum(d.^2,2)); vis = find((d*up')./rg >= sind(10));
        globe_stations(ax1,ST,c.Re,gsLL);
        for k = vis', plot3(ax1,[gsp(1) S0(k,1)],[gsp(2) S0(k,2)],[gsp(3) S0(k,3)],'--','Color',[0.2 1 0.6 0.65],'LineWidth',1.1); end
        axis(ax1,'equal'); lim = max(el.a)*1.12; xlim(ax1,[-lim lim]); ylim(ax1,[-lim lim]); zlim(ax1,[-lim lim]); view(ax1,[132 24]); grid(ax1,'on');
        set(ax1,'GridColor',[0.25 0.3 0.4],'GridAlpha',0.35); camlight(ax1,'headlight');
        title(ax1,sprintf('%s: %d sats, %d planes (SSO 3x18 | MID 8x16 @55° | LOW 4x10 @25°) | %d LOS to GS',tt,numel(el.a),P,numel(vis)),'Color','w','FontSize',10,'FontWeight','bold');
        xlabel(ax1,'X [km]'); ylabel(ax1,'Y [km]'); zlabel(ax1,'Z [km]');
        ax2 = axes('Parent',f,'Position',[0.52 0.27 0.47 0.56]); set(ax2,'Color',dk.map,'XColor','w','YColor','w'); hold(ax2,'on');
        plot(ax2,coast_lon,coast_lat,'-','Color',[0.45 0.55 0.65],'LineWidth',0.7,'HandleVisibility','off');
        rep = [find(el.shell==0,1) find(el.shell==1,1) find(el.shell==2,1)]; rc = [0.35 0.8 1; 1 0.55 0.25; 0.75 0.55 1]; nm = {'SSO plane','MID plane','LOW plane'};
        for r = 1:3
            t1 = 0:60:2*pi/el.u_dot(rep(r)); sub = vp_subset(el, (1:numel(el.a))'==rep(r)); [pp,~] = vp_propagate(sub,t1,c);
            xyz = squeeze(pp(1,:,:))'; lo = atan2d(xyz(:,2),xyz(:,1)); la = atan2d(xyz(:,3),hypot(xyz(:,1),xyz(:,2)));
            j = find(abs(diff(lo))>180); for q = numel(j):-1:1, lo = [lo(1:j(q));NaN;lo(j(q)+1:end)]; la = [la(1:j(q));NaN;la(j(q)+1:end)]; end
            plot(ax2,lo,la,'-','Color',rc(r,:),'LineWidth',1.5,'DisplayName',['1-orbit ground track: ' nm{r}]);
        end
        lo0 = atan2d(S0(:,2),S0(:,1)); la0 = atan2d(S0(:,3),hypot(S0(:,1),S0(:,2)));
        for p = 0:P-1, m = el.plane==p; scatter(ax2,lo0(m),la0(m),30,pc(p+1,:),'filled','MarkerEdgeColor','w','LineWidth',0.3,'HandleVisibility','off'); end
        for k = vis(1:min(4,numel(vis)))'
            r = norm(S0(k,:)); lam = rad2deg(pi/2-deg2rad(10)-asin(c.Re/r*cosd(10))); [fa,fo] = scircle(la0(k),lo0(k),lam,72); plot(ax2,fo,fa,':','Color',[0.25 1 0.65],'LineWidth',1,'HandleVisibility','off');
        end
        map_stations(ax2,ST,gsLL);
        xlim(ax2,[-180 180]); ylim(ax2,[-90 90]); xticks(ax2,-180:60:180); yticks(ax2,-90:30:90); grid(ax2,'on'); set(ax2,'GridColor',[0.3 0.38 0.48],'GridAlpha',0.4); pbaspect(ax2,[2 1 1]);
        xlabel(ax2,'Longitude [deg]'); ylabel(ax2,'Latitude [deg]'); title(ax2,'Sub-satellite positions (t=0), 1-orbit ground tracks & tracking stations','Color','w','FontSize',11,'FontWeight','bold');
        lg = legend(ax2,'Location','southoutside','NumColumns',3,'FontSize',8,'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5]);
        save_fig(f,out,'01_constellation_3d_groundtracks.png');
    end

    %% 2. global heat-maps (regular 5x10 deg grid, 24 h) at 15 deg mask
    if want(2)
        lat_v = -87.5:5:87.5; lon_v = -175:10:175; [LO,LA] = meshgrid(lon_v,lat_v); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt;
        fig2 = figure('Color','w','Position',[80 60 1440 820],'Visible','off'); mk = 15;
        r = vp_eval(el,LA(:),LO(:),t,mk,c); sh = @(X) reshape(X,numel(lat_v),numel(lon_v));
        nv = double(r.nvis); wl = cosd(LA(:)); avail = 100*sum(wl.*mean(nv>=4 & r.pdop<=cfg.sim.pdop_max,2))/sum(wl);
        pdopM = sh(nanmedian_(r.pdop)); hpe = sh(rowprc(1.7308*r.hdop*cfg.uere_m,95));
        panels = { sh(mean(nv,2)),'Time-Average Visible Satellites N_{vis}  ↑ higher is better','parula','Sats ↑'; sh(min(nv,[],2)),'Worst-Case Minimum Visible Satellites (Time-Min)  ↑','turbo','Min Sats ↑'; ...
                   min(pdopM,10),'Median Position DOP (PDOP)  ↓ lower is better','turbo','PDOP ↓'; min(hpe,30),'95th-Percentile Horizontal Accuracy HPE_{95}  ↓','turbo','HPE_{95} [m] ↓'};
        for k = 1:4
            ax = subplot(2,2,k); imagesc(ax,lon_v,lat_v,panels{k,1}); set(ax,'YDir','normal'); hold(ax,'on'); plot(ax,coast_lon,coast_lat,'k-','LineWidth',0.6);
            plot(ax,ST.lon(2:end),ST.lat(2:end),'wd','MarkerFaceColor',[0.1 0.1 0.1],'MarkerSize',5); plot(ax,gsLL(2),gsLL(1),'w^','MarkerFaceColor','r','MarkerSize',8);
            colormap(ax,panels{k,3}); cb = colorbar(ax); cb.Label.String = panels{k,4}; cb.Label.FontWeight = 'bold';
            xlim(ax,[-180 180]); ylim(ax,[-90 90]); xticks(ax,-180:60:180); yticks(ax,-90:30:90); grid(ax,'on'); xlabel(ax,'Longitude [deg]'); ylabel(ax,'Latitude [deg]'); title(ax,panels{k,2},'FontSize',10.5,'FontWeight','bold');
        end
        sgtitle(fig2,sprintf('%s Global Performance Maps (Mask = %d°, area-weighted availability N≥4 & PDOP≤6 = %.1f%% ↑, UERE = %.2f m; ▲ = Bengaluru GS, ◆ = other tracking stations)',tt,mk,avail,cfg.uere_m),'FontSize',12,'FontWeight','bold');
        save_fig(fig2,out,'02_global_fom_heatmaps.png');
    end

    %% 3. statistical bounds (legacy 6-panel layout) at the 15 deg mask
    if want(3)
        r = RES(1).m15; lv = unique(g.lat(gm)); nL = numel(lv); tmin = (0:size(r.nvis,2)-1)*cfg.sim.dt/60;
        nvM = zeros(nL,1); nvMin = nvM; nvMax = nvM; nv5 = nvM; pdM = nvM; pdMin = nvM; pdP95 = nvM; pdMax = nvM;
        for b = 1:nL
            m = gm & g.lat==lv(b); X = double(r.nvis(m,:)); X = X(:); Pd = r.pdop(m,:); Pd = Pd(:); Pd = Pd(~isnan(Pd)); if isempty(Pd), Pd = NaN; end
            nvM(b) = mean(X); nvMin(b) = min(X); nvMax(b) = max(X); nv5(b) = prc(X,5); pdM(b) = mean(Pd); pdMin(b) = min(Pd); pdP95(b) = prc(Pd,95); pdMax(b) = max(Pd);
        end
        f3 = figure('Color','w','Position',[40 40 1600 900],'Visible','off'); lw = 2; bl = [0 0 0.9]; mg = [0.95 0 0.95];
        ax = subplot(2,3,1); hold on; fill([lv;flipud(lv)],[nvMin;flipud(nvMax)],[0.85 0.93 1],'EdgeColor','none'); plot(lv,nvM,'-','Color',bl,'LineWidth',2.5); plot(lv,nv5,'g--','LineWidth',lw); plot(lv,nvMin,'r:','LineWidth',2); yline(4,'--','Color',[0.3 0.3 0.3],'LineWidth',1.5);
        grid on; xlim([-90 90]); xlabel('Latitude [deg]'); ylabel('Visible Satellites [-]  ↑'); title('Visibility vs. Latitude  (↑ higher is better)','FontWeight','bold'); legend({'Min–Max Envelope','Mean N_{vis}','5th Percentile','Absolute Min','4-Sat Threshold'},'FontSize',8,'Location','north'); ax.FontSize = 10;
        ax = subplot(2,3,2); hold on; fill([lv;flipud(lv)],[pdMin;flipud(pdP95)],[0.85 0.93 1],'EdgeColor','none'); plot(lv,pdM,'-','Color',bl,'LineWidth',2.5); plot(lv,pdP95,'--','Color',mg,'LineWidth',lw); plot(lv,pdMax,'r:','LineWidth',2);
        grid on; xlim([-90 90]); ylim([0 min(10,max(pdP95)*1.5)]); xlabel('Latitude [deg]'); ylabel('PDOP [-]  ↓'); title('PDOP Bounds vs. Latitude  (↓ lower is better)','FontWeight','bold'); legend({'Min–P95 Envelope','Mean PDOP','95th Percentile','Absolute Max'},'FontSize',8,'Location','north'); ax.FontSize = 10;
        ax = subplot(2,3,3); hold on; tgt = [0 77.5; 15 77.5; 45 77.5; 80 77.5]; tl = {'Equator (0°N)','Bengaluru Band (15°N)','Mid-Lat (45°N)','Polar (80°N)'}; cl = [0.85 0.33 0.1; 0 0.45 0.74; 0.47 0.67 0.19; 0.49 0.18 0.56];
        for q = 1:4, dd = (g.lat-tgt(q,1)).^2 + (mod(g.lon-tgt(q,2)+180,360)-180).^2; dd(~gm) = inf; [~,ix] = min(dd); plot(tmin,min(r.pdop(ix,:),10),'-','Color',cl(q,:),'LineWidth',1.8); end
        grid on; xlabel('Simulation Time [min]'); ylabel('Instantaneous PDOP [-]  ↓'); title('PDOP Time-Series, Representative Latitudes  (↓)','FontWeight','bold'); legend(tl,'FontSize',8,'Location','northeast'); ylim([1 8]); xlim([0 tmin(end)]); ax.FontSize = 10;
        ax = subplot(2,3,4); hold on; le = -180:12:180; lc = (le(1:end-1)+le(2:end))/2; lm = zeros(size(lc)); l95 = lm; lmx = lm;
        for b = 1:numel(lc), m = vp_zone(g,'core') & g.lon>=le(b) & g.lon<le(b+1); Pd = r.pdop(m,:); Pd = Pd(~isnan(Pd)); lm(b) = mean(Pd); l95(b) = prc(Pd,95); lmx(b) = max(Pd); end
        plot(lc,lm,'-o','Color',bl,'LineWidth',2,'MarkerFaceColor',bl,'MarkerSize',4); plot(lc,l95,'-s','Color',mg,'LineWidth',2,'MarkerFaceColor',mg,'MarkerSize',4); plot(lc,lmx,'r:','LineWidth',2);
        grid on; xlim([-180 180]); ylim([0 12]); xlabel('Longitude [deg]'); ylabel('PDOP [-]  ↓'); title('Longitudinal Uniformity, core band 20°S–55°N  (↓)','FontWeight','bold'); legend({'Mean PDOP','95th Pct PDOP','Max PDOP (clipped at 12)'},'FontSize',8,'Location','northeast'); ax.FontSize = 10;
        ax = subplot(2,3,5); hold on; mets = {'hdop','vdop','pdop','gdop'}; ml = {'HDOP','VDOP','PDOP','GDOP'}; cc = lines(4); w = g.w(gm); 
        for q = 1:4
            X = r.(mets{q})(gm,1:2:end); W = repmat(w,1,size(X,2)); x = X(:); ww = W(:); ok = ~isnan(x); [xs,ix] = sort(x(ok)); wo = ww(ok); cw = cumsum(wo(ix)); cw = 100*cw/cw(end);
            stp = max(1,floor(numel(xs)/800)); plot(xs(1:stp:end),cw(1:stp:end),'-','Color',cc(q,:),'LineWidth',2.2);
        end
        yline(95,'--','Color',[0.3 0.3 0.3]); text(0.55,96.5,'95th Percentile','FontSize',8); grid on; xlim([0.5 6]); ylim([0 100]); xlabel('DOP Value [-]  ↓'); ylabel('Cumulative Probability [%]'); title('Global Empirical CDF of DOP Metrics (curve further left = better)','FontWeight','bold'); legend(ml,'Location','southeast','FontSize',8); ax.FontSize = 10;
        ax = subplot(2,3,6); hold on; zn = {'Equatorial |φ|≤20°','Mid-lat 20–55°','High-lat 55–70°','Polar >70°'}; zm = {abs(g.lat)<=20, abs(g.lat)>20&abs(g.lat)<=55, abs(g.lat)>55&abs(g.lat)<=70, abs(g.lat)>70}; B = zeros(4,3);
        for q = 1:4, m = gm & zm{q}; Pd = r.pdop(m,:); Pd = Pd(~isnan(Pd)); B(q,:) = [mean(Pd) prc(Pd,95) max(Pd)]; end
        b = bar(B); b(1).FaceColor = [0.2 0.55 0.9]; b(2).FaceColor = [0.9 0.5 0.15]; b(3).FaceColor = [0.78 0.2 0.25]; set(ax,'XTick',1:4,'XTickLabel',zn,'YScale','log'); ylabel('PDOP [-]  ↓ (log)'); grid on; title('PDOP Statistical Bounds by Latitude Zone  (↓)','FontWeight','bold'); legend({'Average','95th Percentile','Max (Worst-Case)'},'FontSize',8,'Location','northwest'); ax.FontSize = 9;
        sgtitle(sprintf('%s Statistical Performance Breakdown (15° Mask, 24 h window; PDOP only where N_{vis} ≥ 4)',tt),'FontSize',14,'FontWeight','bold');
        save_fig(f3,out,'03_fom_statistical_bounds.png');
    end

    %% 4. trade-off dashboard
    if want(4)
        f4 = figure('Color','w','Position',[60 60 1500 900],'Visible','off'); blue = [0 0.2 0.8]; red = [0.9 0.1 0.1];
        ax = subplot(2,2,1); yyaxis left; plot(AV(:,1),AV(:,2),'-o','Color',blue,'LineWidth',2,'MarkerFaceColor','w'); ylabel('Mean visible sats (core, 15° mask)  ↑','Color',blue); ax.YAxis(1).Color = blue;
        yyaxis right; plot(AV(:,1),AV(:,4),'-s','Color',red,'LineWidth',2,'MarkerFaceColor','w'); ylabel('PDOP≤6 availability % (core)  ↑','Color',red); ax.YAxis(2).Color = red;
        xline(1400,'k--','LineWidth',1.6); patch([1000 1500 1500 1000],[ax.YLim(1) ax.YLim(1) ax.YLim(2) ax.YLim(2)],[0.5 0.9 0.5],'FaceAlpha',0.12,'EdgeColor','none'); xlabel('Mid-shell altitude [km] (222 sats fixed)'); grid on;
        title('Altitude Trade: Coverage Strength vs Altitude (Selected: 1400 km)','FontWeight','bold');
        ax = subplot(2,2,2); h = [DSP.h]; yyaxis left; plot(h,[DSP.dv5],'-d','Color',[0 0.55 0.4],'LineWidth',2,'MarkerFaceColor','w'); hold on; plot(h,[DSP.dv25],'--d','Color',[0 0.55 0.4],'LineWidth',1.2); ylabel('Disposal \DeltaV [m/s]  ↓  (solid 5 yr / dashed 25 yr decay)'); ax.YAxis(1).Color = [0 0.55 0.4];
        yyaxis right; plot(AV(:,1),AV(:,6),'-^','Color',[0.9 0 0.9],'LineWidth',2,'MarkerFaceColor','w'); ylabel('Max Doppler rate [Hz/s]  ↓'); ax.YAxis(2).Color = [0.9 0 0.9]; xline(1400,'k--','LineWidth',1.6); xlabel('Altitude [km]'); grid on;
        title('Orbital Sustainability (\DeltaV ↓) vs Doppler Dynamics (↓)','FontWeight','bold');
        ax = subplot(2,2,3); hold on; names = {cons.name}; Ns = arrayfun(@(q) numel(RES(q).el.a), 1:numel(cons)); p95 = zeros(1,numel(cons)); av = p95;
        for q = 1:numel(cons), rr = RES(q).m15; mc = vp_zone(g,'core'); w = vp_weights(g); s = vp_stats(rr.pdop,w,mc); p95(q) = s.p95; a = vp_stats(double(rr.nvis>=4 & rr.pdop<=6),w,mc); av(q) = 100*a.mean; end
        on = p95 <= 12; scatter(Ns(on)',p95(on)',190,av(on)','filled','MarkerEdgeColor','k'); colormap(ax,'parula'); cb = colorbar; cb.Label.String = 'Core availability @15° [%]  ↑'; clim([60 100]);
        dy = [1.1 -1.1 1.1 1.1 1.1]; dx = [-10 6 6 6 6];
        for q = find(on), text(Ns(q)+dx(q),p95(q)+dy(q),sprintf('%s (%.1f%%)',names{q},av(q)),'FontSize',8,'FontWeight','bold'); end
        for q = find(~on), text(0.98,0.93-0.06*find(find(~on)==q),sprintf('%s: P95 PDOP = %.0f, avail %.1f%% (off scale)',names{q},p95(q),av(q)),'Units','normalized','HorizontalAlignment','right','FontSize',8,'Color',[0.5 0.1 0.1]); end
        plot(Ns(1),p95(1),'p','MarkerSize',20,'MarkerFaceColor',[0 0.7 0.2],'MarkerEdgeColor','k'); xlabel('Total operational satellites [CAPEX proxy]  ↓'); ylabel('Core 95th-pct PDOP @15° mask  ↓'); grid on; xlim([190 290]); ylim([0 12]);
        title('Architecture Trade Space: CAPEX vs 95% PDOP & Availability (best = bottom-left)','FontWeight','bold');
        ax = subplot(2,2,4); A2 = zeros(numel(cons),2); for q = 1:numel(cons), for mm = 1:2, mk = [10 15]; rr = RES(q).(sprintf('m%d',mk(mm))); s = vp_stats(double(rr.nvis>=4 & rr.pdop<=6),vp_weights(g),vp_zone(g,'core')); A2(q,mm) = 100*s.mean; end, end
        [~,o] = sort(A2(:,2)); b = barh(A2(o,:)); b(1).FaceColor = [0 0.45 0.74]; b(2).FaceColor = [0.93 0.69 0.13]; set(ax,'YTick',1:numel(cons),'YTickLabel',names(o)); xlabel('Core availability (N≥4 & PDOP≤6) [%]  ↑'); xlim([0 105]); grid on; legend('10° mask','15° mask','Location','southoutside','Orientation','horizontal');
        title('Ranked Availability by Constellation  (↑ longer is better)','FontWeight','bold');
        sgtitle(sprintf('%s System Trade-Off & Constellation Comparison',tt),'FontSize',13,'FontWeight','bold'); save_fig(f4,out,'04_tradeoff_dashboard.png');
    end

    %% 5. ISL: spanning tree from ONE ground station + logical hop grid (plane x slot) + hop histogram (legacy layout)
    if want(5)
        sn = ISL.x3fixed_1.snap; N = numel(el.a); E = [sn.efix; sn.edyn]+1; G = graph(E(:,1),E(:,2),[],N); vis = sn.vis(:);
        ecc = arrayfun(@(v) max(distances(G,v)), vis); [~,qb] = min(ecc); root = vis(qb); hop = distances(G,root)'+1; hop = hop(:); mh = max(hop(isfinite(hop))); hop(isinf(hop)) = mh;
        tr = shortestpathtree(G,root); EN = tr.Edges.EndNodes; cm = turbo(mh); Pw = sn.pos; gsp = sn.gs;
        f5 = figure('Color',bg,'Position',[40 40 1620 820],'Visible','off');
        ax1 = axes('Parent',f5,'Position',[0.01 0.04 0.46 0.86]); set(ax1,'Color',dk.ax,'XColor','w','YColor','w','ZColor','w'); vp_earth(ax1,c.Re,true); hold(ax1,'on');
        for q = 1:size(EN,1), a = EN(q,1); b2 = EN(q,2); hh = max(hop(a),hop(b2)); plot3(ax1,[Pw(a,1) Pw(b2,1)],[Pw(a,2) Pw(b2,2)],[Pw(a,3) Pw(b2,3)],'-','Color',cm(min(mh,max(1,hh)),:),'LineWidth',1.3); end
        scatter3(ax1,Pw(:,1),Pw(:,2),Pw(:,3),44,cm(min(mh,max(1,hop)),:),'filled','MarkerEdgeColor','w','LineWidth',0.3);
        plot3(ax1,[gsp(1) Pw(root,1)],[gsp(2) Pw(root,2)],[gsp(3) Pw(root,3)],'-','Color',[1 0.9 0.1],'LineWidth',2.4);
        scatter3(ax1,gsp(1),gsp(2),gsp(3),150,[1 .85 .1],'^','filled','MarkerEdgeColor','k'); scatter3(ax1,Pw(root,1),Pw(root,2),Pw(root,3),220,[1 .9 .1],'p','filled','MarkerEdgeColor','k');
        axis(ax1,'equal'); lim = max(el.a)*1.12; xlim(ax1,[-lim lim]); ylim(ax1,[-lim lim]); zlim(ax1,[-lim lim]); view(ax1,[145 20]); grid(ax1,'on'); set(ax1,'GridColor',[0.25 0.3 0.4],'GridAlpha',0.35); camlight(ax1,'headlight');
        title(ax1,sprintf('Minimum RF ISL Spanning Tree from 1 GS (Bengaluru, single beam)\n1 GS Link + %d ISLs = %d Total Links | Max Depth = %d Hops',N-1,N,mh),'Color','w','FontSize',10.5,'FontWeight','bold'); xlabel(ax1,'X [km]'); ylabel(ax1,'Y [km]'); zlabel(ax1,'Z [km]');
        Smax = max(arrayfun(@(s) s.S, cfg.proposed)); HG = nan(Smax,P); for i = 1:N, HG(el.slot(i)+1,el.plane(i)+1) = hop(i); end
        ax2 = axes('Parent',f5,'Position',[0.53 0.56 0.37 0.34]); imh = imagesc(ax2,1:P,1:Smax,HG); set(imh,'AlphaData',~isnan(HG)); set(ax2,'YDir','normal','Color',[0.08 0.1 0.14],'XColor','w','YColor','w'); colormap(ax2,cm); clim(ax2,[1 mh]); cb = colorbar(ax2); cb.Color = 'w'; cb.Label.String = 'Hops from Ground Station ↓'; cb.Label.Color = 'w'; hold(ax2,'on');
        for pp = 1:P, for s = 1:Smax, if ~isnan(HG(s,pp)), text(ax2,pp,s,sprintf('%d',HG(s,pp)),'HorizontalAlignment','center','Color','w','FontSize',7,'FontWeight','bold'); end, end, end
        plot(ax2,el.plane(root)+1,el.slot(root)+1,'wp','MarkerSize',14,'MarkerFaceColor',[1 .9 .1],'MarkerEdgeColor','k'); xticks(ax2,1:P); yticks(ax2,1:2:Smax);
        xlabel(ax2,sprintf('Orbital Plane Index (SSO 1–3 | MID 4–11 | LOW 12–%d)',P)); ylabel(ax2,sprintf('Satellite Index in Plane (S = 1..%d)',Smax)); title(ax2,sprintf('Logical Constellation Hop Map (★ = GS gateway sat, %d%% reachable, 3 fixed + 1 temp ISL)',round(100*mean(isfinite(distances(G,root))))),'Color','w','FontSize',10,'FontWeight','bold');
        ax3 = axes('Parent',f5,'Position',[0.53 0.08 0.45 0.34]); set(ax3,'Color',[0.08 0.10 0.14],'XColor','w','YColor','w'); hold(ax3,'on'); cnt = histcounts(hop,[1:mh+1]-0.5); bh = bar(ax3,1:mh,cnt,0.68,'FaceColor','flat'); bh.CData = cm;
        for k = 1:mh, text(ax3,k,cnt(k)+max(cnt)*0.03,sprintf('%d',cnt(k)),'HorizontalAlignment','center','Color','w','FontSize',8.5); end
        grid(ax3,'on'); set(ax3,'GridColor',[0.3 0.35 0.45],'GridAlpha',0.4); xticks(ax3,1:mh); ylim(ax3,[0 max(cnt)*1.2]); xlabel(ax3,'Hop Distance from Ground Station  (fewer hops = lower latency ↓)'); ylabel(ax3,'Number of Satellites Reached');
        d = sqrt(sum((Pw(sn.efix(:,1)+1,:)-Pw(sn.efix(:,2)+1,:)).^2,2)); lam = c.c*1e3/(cfg.isl.f_GHz*1e9); fspl = 20*log10(4*pi*cfg.isl.rmax*1e3/lam); cn0 = 10*log10(cfg.isl.Pt_W)+2*cfg.isl.G_dBi-fspl-2-10*log10(1.38e-23*350);
        title(ax3,sprintf('Hop Distribution | mean fixed ISL = %.0f km, max = %.0f km | %.0f GHz C/N_0 @ %d km = %.1f dB-Hz ↑',mean(d),max(d),cfg.isl.f_GHz,cfg.isl.rmax,cn0),'Color','w','FontSize',9.5,'FontWeight','bold');
        save_fig(f5,out,'05_isl_network.png');
    end

    %% 6. phased deployment
    if want(6)
        f6 = figure('Color','w','Position',[60 60 1400 480],'Visible','off'); s = [PH.sats];
        subplot(1,2,1); hold on; plot(s,[PH.india10],'-o','Color',[0 0.45 0.74],'LineWidth',2,'MarkerFaceColor','w'); plot(s,[PH.india15],'-s','Color',[0.85 0.33 0.1],'LineWidth',2,'MarkerFaceColor','w'); plot(s,[PH.core10],'--o','Color',[0 0.45 0.74],'LineWidth',1.2); plot(s,[PH.core15],'--s','Color',[0.85 0.33 0.1],'LineWidth',1.2);
        grid on; xlabel('Satellites launched (cumulative, 1 plane per launch)'); ylabel('% of time with ≥4 satellites  ↑'); legend('India @10°','India @15°','Core @10°','Core @15°','Location','southeast'); title('Phased Deployment: Coverage Growth  (↑)','FontWeight','bold');
        xline(72,'k:','HandleVisibility','off'); xline(104,'k:','HandleVisibility','off'); xline(222,'k:','HandleVisibility','off'); text(73,8,'Phase 1 MVP','Rotation',90); text(105,8,'Phase 2','Rotation',90);
        subplot(1,2,2); hold on; plot(s,[PH.mean_india10],'-o','Color',[0 0.45 0.74],'LineWidth',2,'MarkerFaceColor','w'); plot(s,[PH.mean_india15],'-s','Color',[0.85 0.33 0.1],'LineWidth',2,'MarkerFaceColor','w'); yline(4,'k--'); grid on;
        xlabel('Satellites launched'); ylabel('Mean visible satellites over India  ↑'); legend('10° mask','15° mask','4 needed','Location','northwest'); title('India Mean Visibility  (↑)','FontWeight','bold'); save_fig(f6,out,'06_phased_deployment.png');
    end

    %% 7. failure resilience
    if want(7)
        f7 = figure('Color','w','Position',[60 60 1300 450],'Visible','off'); k = [SP.deg.k];
        subplot(1,2,1); yyaxis left; plot(k,[SP.deg.p4_15],'-o','LineWidth',2,'MarkerFaceColor','w'); ylabel('Core % time ≥4 sats (15° mask, worst of 6 draws)  ↑'); yyaxis right; plot(k,[SP.deg.mean15],'-s','LineWidth',2,'MarkerFaceColor','w'); ylabel('Mean visible sats  ↑'); xlabel('Simultaneous random satellite failures'); grid on; title('Graceful degradation','FontWeight','bold');
        subplot(1,2,2); plot(k,[SP.deg.min10],'-o',k,[SP.deg.min15],'-s','LineWidth',2,'MarkerFaceColor','w'); grid on; xlabel('Simultaneous random satellite failures'); ylabel('Minimum visible sats (core)  ↑'); legend('10° mask','15° mask'); yline(4,'k--'); title('Worst-case satellite count','FontWeight','bold'); save_fig(f7,out,'07_failure_resilience.png');
    end

    %% 9. latitude profiles, all constellations, both masks
    if want(9)
        col = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.49 0.18 0.56; 0.93 0.69 0.13];
        f3 = figure('Color','w','Position',[50 50 1500 850],'Visible','off'); edges = -90:10:90; ctr = (edges(1:end-1)+edges(2:end))/2; k = 0;
        yl = {'Mean visible sats  ↑','Min visible sats  ↑','Availability % (N≥4 & PDOP≤6)  ↑'};
        for mk = [10 15]
            for metric = 1:3
                k = k+1; subplot(2,3,k); hold on;
                for ci = 1:numel(cons)
                    rr = RES(ci).(sprintf('m%d',mk)); v = zeros(size(ctr));
                    for b = 1:numel(ctr)
                        m = gm & g.lat>=edges(b) & g.lat<edges(b+1); X = double(rr.nvis(m,:)); A = rr.nvis(m,:)>=4 & rr.pdop(m,:)<=6;
                        if metric==1, v(b)=mean(X(:)); elseif metric==2, v(b)=min(X(:)); else, v(b)=100*mean(A(:)); end
                    end
                    plot(ctr,v,'-o','Color',col(ci,:),'LineWidth',1.6,'MarkerSize',5,'MarkerFaceColor',col(ci,:));
                end
                grid on; xlabel('Latitude [deg]'); xline([-20 55],'k:'); xlim([-90 90]); ylabel(yl{metric}); title(sprintf('Elevation mask %d°',mk),'FontWeight','bold');
                if k==3, legend({cons.name},'Location','southwest','FontSize',8); end
            end
        end
        sgtitle(sprintf('Coverage vs latitude: %s against baseline and comparison constellations (dotted = 20°S / 55°N design band)',tt),'FontWeight','bold');
        save_fig(f3,out,'09_latitude_profiles.png');
    end

    %% 10. single-beam ground-station contact schedule (data dissemination)
    if want(10)
        S = vp_isl_sched(el,ISL,cfg); f10 = figure('Color',bg,'Position',[40 60 1500 640],'Visible','off');
        ax = axes('Parent',f10,'Position',[0.06 0.14 0.40 0.74]); set(ax,'Color',dk.map,'XColor','w','YColor','w'); hold(ax,'on');
        td = S.direct_t/60; semilogx(ax,td,1:numel(td),'-','Color',[1 0.55 0.2],'LineWidth',2.4); set(ax,'XScale','log'); hold(ax,'on');
        a3 = sort(S.arr{3,1}(isfinite(S.arr{3,1}))); semilogx(ax,a3/60,1:numel(a3),'-','Color',[0.3 0.9 1],'LineWidth',2.4);
        yline(ax,numel(el.a),':','Color',[0.7 0.8 0.9]); grid(ax,'on'); set(ax,'GridColor',[0.3 0.38 0.48],'GridAlpha',0.4); xlim(ax,[0.5 2000]); ylim(ax,[0 numel(el.a)*1.05]);
        xlabel(ax,'Time since start of upload [min] (log)  ↓ sooner is better'); ylabel(ax,'Satellites holding the new message  ↑');
        legend(ax,{sprintf('No ISL: GS visits each sat alone (all %d done after %.1f h)',numel(el.a),S.direct_all_s/3600),sprintf('3 fixed + 1 temp ISL: 1 gateway, flood (all done in %.0f s)',S.t_done(3,1))},'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5],'Location','southeast','FontSize',9);
        title(ax,'One GS, one beam: sequential contacts vs ISL flooding','Color','w','FontWeight','bold');
        ax = axes('Parent',f10,'Position',[0.56 0.14 0.40 0.74]); set(ax,'Color',dk.map,'XColor','w','YColor','w'); hold(ax,'on');
        b = bar(ax,S.t_done'); cb = [0.35 0.8 1; 0.55 0.9 0.4; 1 0.55 0.2; 0.8 0.5 1]; for q = 1:4, b(q).FaceColor = cb(q,:); end
        set(ax,'XTick',1:4,'XTickLabel',{'1 gateway','2 gateways','3 gateways','4 gateways'}); ylabel(ax,'Time until all REACHABLE sats are updated [s]  ↓'); grid(ax,'on'); set(ax,'GridColor',[0.3 0.38 0.48],'GridAlpha',0.4);
        lab = arrayfun(@(q) sprintf('%s (%.0f%% reach)',S.topo{q},S.reach(q)),1:4,'UniformOutput',false); legend(ax,lab,'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5],'Location','northwest','FontSize',9);
        title(ax,sprintf('Contact time per gateway t_c = %.0f s, ISL hop t_{hop} = %.1f s (assumed)',S.t_contact,S.t_hop),'Color','w','FontWeight','bold');
        annotation(f10,'textbox',[0.05 0.915 0.9 0.07],'String',sprintf('Single-beam ground station: one satellite at a time; contact = %g s acquisition/slew + %g MB at %g Mbps. A second gateway costs another t_c, so extra gateways do not pay off once the ISL graph reaches everything.',cfg.isl.t_contact_s,cfg.isl.msg_MB,cfg.isl.gs_rate_Mbps),'Color','w','EdgeColor','none','FontSize',10,'FontWeight','bold','HorizontalAlignment','center');
        save_fig(f10,out,'10_gs_contact_schedule.png');
    end
    %% 11-13. architecture comparison figures (cons order: TRISHELL, Baseline-200, Vyomic 244, Xona 258)
    colA = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.00 0.45 0.74; 0.93 0.69 0.13];
    if want(11)
        lat_v = -87.5:5:87.5; lon_v = -175:10:175; [LO,LA] = meshgrid(lon_v,lat_v); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt; idx = [1 3 4]; sh = @(X) reshape(X,numel(lat_v),numel(lon_v));
        f11 = figure('Color','w','Position',[60 40 1500 980],'Visible','off'); 
        for j = 1:3
            r = vp_eval(RES(idx(j)).el,LA(:),LO(:),t,15,c); nv = double(r.nvis); av = 100*mean(nv>=4 & r.pdop<=cfg.sim.pdop_max,2); wl = cosd(LA(:)); aw = sum(wl.*av)/sum(wl);
            M = {sh(mean(nv,2)),'Mean visible satellites  ↑','parula',[4 13]; sh(min(nv,[],2)),'Minimum visible satellites (worst epoch)  ↑','turbo',[0 8]; sh(av),'Availability, % of time (N≥4 & PDOP≤6)  ↑','turbo',[50 100]};
            for q = 1:3
                ax = subplot(3,3,(q-1)*3+j); imagesc(ax,lon_v,lat_v,M{q,1}); set(ax,'YDir','normal'); hold(ax,'on'); plot(ax,coast_lon,coast_lat,'k-','LineWidth',0.5); plot(ax,gsLL(2),gsLL(1),'w^','MarkerFaceColor','r','MarkerSize',7);
                colormap(ax,M{q,3}); clim(ax,M{q,4}); cb = colorbar(ax); cb.Label.String = M{q,2}; xlim(ax,[-180 180]); ylim(ax,[-90 90]); xticks(ax,-180:90:180); yticks(ax,-90:30:90); grid(ax,'on');
                if q==1, title(ax,sprintf('%s (%d sats)',cons(idx(j)).name,numel(RES(idx(j)).el.a)),'FontWeight','bold'); end
                if q==3, xlabel(ax,sprintf('Longitude [deg]   (area-weighted availability %.1f%%)',aw)); end
                if j==1, ylabel(ax,'Latitude [deg]'); end
            end
        end
        sgtitle('Coverage maps at a 15° elevation mask, 24 h (▲ = Bengaluru)','FontSize',13,'FontWeight','bold'); save_fig(f11,out,'11_architecture_maps.png');
    end
    if want(12)
        idx = [1 2 4]; f12 = figure('Color','w','Position',[50 50 1500 470],'Visible','off'); edges = -90:10:90; ctr = (edges(1:end-1)+edges(2:end))/2; mk = 15; yl = {'Mean visible satellites  ↑','Availability, % of time (N≥4 & PDOP≤6)  ↑'}; ttl12 = {'Mean visible satellites','Availability (N≥4 & PDOP≤6)'};
        for metric = 1:2
            subplot(1,3,metric); hold on;
            for q = idx
                rr = RES(q).m15; v = zeros(size(ctr));
                for b = 1:numel(ctr), m = gm & g.lat>=edges(b) & g.lat<edges(b+1); X = double(rr.nvis(m,:)); A = rr.nvis(m,:)>=4 & rr.pdop(m,:)<=6; if metric==1, v(b)=mean(X(:)); else, v(b)=100*mean(A(:)); end, end
                plot(ctr,v,'-o','Color',colA(q,:),'LineWidth',1.9,'MarkerSize',5,'MarkerFaceColor',colA(q,:),'DisplayName',sprintf('%s (%d)',cons(q).name,numel(RES(q).el.a)));
            end
            grid on; xline([-20 55],'k:','HandleVisibility','off'); xlim([-90 90]); xlabel('Latitude [deg]'); ylabel(yl{metric}); title(ttl12{metric},'FontWeight','bold'); if metric==1, legend('Location','best','FontSize',8); end
        end
        subplot(1,3,3); hold on; zc = vp_zone(g,'core'); zg = vp_zone(g,'global'); w = vp_weights(g); B = zeros(3,2);
        for k = 1:3, q = idx(k); B(k,1) = 100*vp_stats(double(RES(q).m15.nvis>=4 & RES(q).m15.pdop<=6),w,zc).mean; B(k,2) = 100*vp_stats(double(RES(q).m15.nvis>=4 & RES(q).m15.pdop<=6),w,zg).mean; end
        b = bar(B); b(1).FaceColor = [0.2 0.55 0.9]; b(2).FaceColor = [0.9 0.5 0.15]; set(gca,'XTick',1:3,'XTickLabel',arrayfun(@(q) sprintf('%s (%d)',cons(q).name,numel(RES(q).el.a)),idx,'UniformOutput',false)); ylim([0 112]); grid on; ylabel('Availability at 15° mask [%]  ↑'); legend('core 20°S–55°N','global','Location','south','FontSize',8); title('Availability summary','FontWeight','bold');
        for k = 1:3, for h = 1:2, text(k+(h-1.5)*0.29,B(k,h)+2,sprintf('%.1f',B(k,h)),'HorizontalAlignment','center','FontSize',8); end, end
        sgtitle('Rejected alternatives: uniform single shell (Baseline-200) and mid + polar shells (Xona 258) against TRISHELL, 15° mask','FontWeight','bold'); save_fig(f12,out,'12_rejected_alternatives.png');
    end
    if want(13)
        idx = [1 3 4]; f13 = figure('Color','w','Position',[50 50 1500 470],'Visible','off'); w = g.w(gm); mets = {'pdop'};
        for sp = 1:2
            subplot(1,3,sp); hold on; mk = [10 15]; 
            for q = idx
                X = RES(q).(sprintf('m%d',mk(sp))).pdop(gm,1:2:end); W = repmat(w,1,size(X,2)); x = X(:); ww = W(:); ok = ~isnan(x); [xs,ix] = sort(x(ok)); wo = ww(ok); cw = cumsum(wo(ix)); tot = sum(ww); cw = 100*cw/tot; stp = max(1,floor(numel(xs)/800));
                plot(xs(1:stp:end),cw(1:stp:end),'-','Color',colA(q,:),'LineWidth',2.2,'DisplayName',cons(q).name);
            end
            yline(95,'--','Color',[0.4 0.4 0.4],'HandleVisibility','off'); grid on; xlim([1 8]); ylim([0 100]); xlabel('PDOP [-]  ↓ (epochs with N<4 never reach 100%)'); ylabel('Cumulative probability [%]'); title(sprintf('Global PDOP CDF, %d° mask',mk(sp)),'FontWeight','bold'); legend('Location','southeast','FontSize',8);
        end
        subplot(1,3,3); hold on; zn = {'core','ext','global'}; zl = {'core 20°S–55°N','±70°','global'}; B = zeros(3,3);
        for k = 1:3, for q = 1:3, rr = RES(idx(q)).m15; B(k,q) = 1.7308*cfg.uere_m*vp_stats(rr.hdop,vp_weights(g),vp_zone(g,zn{k})).p95; end, end
        b = bar(B); for q = 1:3, b(q).FaceColor = colA(idx(q),:); end; set(gca,'XTick',1:3,'XTickLabel',zl); grid on; ylabel('HPE_{95} [m]  ↓'); ylim([0 1.3*max(B(:))]); legend({cons(idx).name},'Location','northwest','FontSize',8); title('95th-percentile horizontal error, 15° mask','FontWeight','bold');
        sgtitle('Geometry and accuracy: TRISHELL, Vyomic 244 and Xona 258','FontWeight','bold'); save_fig(f13,out,'13_dop_accuracy_comparison.png');
    end
    %% 15. launch phasing (same layout as the ISL figure)
    if want(15)
        N = numel(el.a); ord = [PH.plane]; stepOf = zeros(N,1); for k = 1:numel(PH), stepOf(el.plane==PH(k).plane) = k; end
        phaseOf = [1 1 1 1 1 1 2 2 3 3 3 3 4 4 4]; nL = numel(PH); cm = turbo(nL); pn = {'Phase 1 MVP','Phase 2 regional','Phase 3 core + extended','Phase 4 global'}; pcol = [0.95 0.35 0.25; 1 0.75 0.2; 0.35 0.8 0.45; 0.35 0.6 1];
        f15 = figure('Color',bg,'Position',[40 40 1620 820],'Visible','off'); [pos,~] = vp_propagate(el,0,c); S0 = pos(:,:,1);
        ax1 = axes('Parent',f15,'Position',[0.01 0.04 0.46 0.86]); set(ax1,'Color',dk.ax,'XColor','w','YColor','w','ZColor','w'); vp_earth(ax1,c.Re,true); hold(ax1,'on');
        scatter3(ax1,S0(:,1),S0(:,2),S0(:,3),52,pcol(phaseOf(stepOf),:),'filled','MarkerEdgeColor','w','LineWidth',0.4);
        STb = struct('name',{{ST.name{1}}},'lat',ST.lat(1),'lon',ST.lon(1)); globe_stations(ax1,STb,c.Re,gsLL); u = linspace(0,2*pi,181);
        for q = 1:nL, p = PH(q).plane; i = find(el.plane==p,1); a = el.a(i); O = el.raan0(i); ci = cos(el.inc(i)); si = sin(el.inc(i)); plot3(ax1, a*(cos(O)*cos(u)-sin(O)*sin(u)*ci), a*(sin(O)*cos(u)+cos(O)*sin(u)*ci), a*sin(u)*si,'-','Color',[pcol(phaseOf(q),:) 0.35],'LineWidth',1); end
        axis(ax1,'equal'); lim = max(el.a)*1.12; xlim(ax1,[-lim lim]); ylim(ax1,[-lim lim]); zlim(ax1,[-lim lim]); view(ax1,[110 24]); grid(ax1,'on'); set(ax1,'GridColor',[0.25 0.3 0.4],'GridAlpha',0.35); camlight(ax1,'headlight');
        hl = gobjects(4,1); for q = 1:4, hl(q) = scatter3(ax1,NaN,NaN,NaN,60,pcol(q,:),'filled'); end; lg = legend(ax1,hl,pn,'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5],'Location','south','FontSize',9); 
        title(ax1,sprintf('Launch phasing: %d launches (one plane each), %d satellites, colour = phase',nL,N),'Color','w','FontSize',10.5,'FontWeight','bold'); xlabel(ax1,'X [km]'); ylabel(ax1,'Y [km]'); zlabel(ax1,'Z [km]');
        Smax = max(arrayfun(@(s) s.S, cfg.proposed)); P = max(el.plane)+1; HG = nan(Smax,P); for i = 1:N, HG(el.slot(i)+1,el.plane(i)+1) = stepOf(i); end
        ax2 = axes('Parent',f15,'Position',[0.53 0.56 0.37 0.34]); imh = imagesc(ax2,1:P,1:Smax,HG); set(imh,'AlphaData',~isnan(HG)); set(ax2,'YDir','normal','Color',[0.08 0.1 0.14],'XColor','w','YColor','w'); colormap(ax2,cm); clim(ax2,[1 nL]); cb = colorbar(ax2); cb.Color = 'w'; cb.Label.String = 'Launch number'; cb.Label.Color = 'w'; hold(ax2,'on');
        for pp = 1:P, for sl = 1:Smax, if ~isnan(HG(sl,pp)), text(ax2,pp,sl,sprintf('%d',HG(sl,pp)),'HorizontalAlignment','center','Color','w','FontSize',7,'FontWeight','bold'); end, end, end
        xticks(ax2,1:P); yticks(ax2,1:2:Smax); xlabel(ax2,sprintf('Orbital plane (SSO 1–3 | MID 4–11 | LOW 12–%d)',P)); ylabel(ax2,sprintf('Satellite index in plane')); title(ax2,'Launch map: which launch carries which plane (numbers = launch order)','Color','w','FontSize',10,'FontWeight','bold');
        ax3 = axes('Parent',f15,'Position',[0.53 0.08 0.40 0.34]); set(ax3,'Color',[0.08 0.10 0.14],'XColor','w','YColor','w'); hold(ax3,'on'); ns = [PH.sats]; ns = [ns(1) diff(ns)]; yyaxis(ax3,'left'); bh = bar(ax3,1:nL,ns,0.6,'FaceColor','flat'); bh.CData = pcol(phaseOf(1:nL),:); ylabel(ax3,'Satellites on this launch','Color','w'); ax3.YAxis(1).Color = 'w'; ylim(ax3,[0 max(ns)*1.6]);
        yyaxis(ax3,'right'); plot(ax3,1:nL,[PH.india10],'-o','Color',[0.35 0.9 1],'LineWidth',2,'MarkerFaceColor','w'); plot(ax3,1:nL,[PH.india15],'-s','Color',[1 0.6 0.3],'LineWidth',2,'MarkerFaceColor','w'); ylabel(ax3,'India: % of time with ≥4 satellites  ↑','Color',[0.9 0.9 0.9]); ax3.YAxis(2).Color = [0.9 0.9 0.9]; ylim(ax3,[0 105]);
        legend(ax3,{'sats per launch','India @10° mask','India @15° mask'},'TextColor','w','Color',[0.08 0.11 0.16],'EdgeColor',[0.3 0.4 0.5],'Location','northwest','FontSize',8); xticks(ax3,1:nL); xlabel(ax3,'Launch number'); grid(ax3,'on'); set(ax3,'GridColor',[0.3 0.35 0.45],'GridAlpha',0.4);
        title(ax3,'Satellites per launch and India four-fold coverage growth','Color','w','FontSize',10,'FontWeight','bold'); save_fig(f15,out,'15_launch_phasing.png');
    end
end

function globe_stations(ax,ST,Re,gsLL)
    for k = 1:numel(ST.lat)
        [u,~,~] = vp_userframe(ST.lat(k),ST.lon(k)); p = Re*1.005*u;
        if k == 1, scatter3(ax,p(1),p(2),p(3),130,[1 .85 .1],'^','filled','MarkerEdgeColor','k'); text(ax,p(1)*1.12,p(2)*1.12,p(3)*1.12,'  Bengaluru GS','Color',[1 .9 .25],'FontWeight','bold','FontSize',9);
        else, scatter3(ax,p(1),p(2),p(3),46,[1 1 1],'d','filled','MarkerEdgeColor',[0.2 0.2 0.2]); text(ax,p(1)*1.07,p(2)*1.07,p(3)*1.07,[' ' strtok(ST.name{k},' (')],'Color',[0.85 0.95 1],'FontSize',7); end
    end
end
function map_stations(ax,ST,gsLL)
    plot(ax,ST.lon(2:end),ST.lat(2:end),'d','MarkerFaceColor','w','MarkerEdgeColor',[0.2 0.2 0.2],'MarkerSize',6,'DisplayName','Tracking stations');
    for k = 2:numel(ST.lat), text(ax,ST.lon(k)+3,ST.lat(k)+4,strtok(ST.name{k},' ('),'Color',[0.85 0.95 1],'FontSize',7); end
    scatter(ax,gsLL(2),gsLL(1),130,[1 .85 .1],'^','filled','MarkerEdgeColor','k','DisplayName','Bengaluru GS (ISTRAC)');
end
function q = prc(x,p), x = sort(x(~isnan(x))); if isempty(x), q = NaN; else, q = x(max(1,ceil(p/100*numel(x)))); end, end
function save_fig(f,out,name), exportgraphics(f,fullfile(out,name),'Resolution',200,'BackgroundColor',f.Color); close(f); end
function m = nanmedian_(X), m = zeros(size(X,1),1); for i = 1:size(X,1), v = X(i,~isnan(X(i,:))); if isempty(v), m(i) = NaN; else, m(i) = median(v); end, end, end
function q = rowprc(X,p), q = zeros(size(X,1),1); for i = 1:size(X,1), v = sort(X(i,~isnan(X(i,:)))); if isempty(v), q(i) = NaN; else, q(i) = v(max(1,ceil(p/100*numel(v)))); end, end, end
function [lat_c,lon_c] = scircle(lat0,lon0,rad,n)
    az = linspace(0,360,n); lat_c = asind(sind(lat0).*cosd(rad)+cosd(lat0).*sind(rad).*cosd(az)); lon_c = lon0+atan2d(sind(az).*sind(rad).*cosd(lat0),cosd(rad)-sind(lat0).*sind(lat_c)); lon_c = mod(lon_c+180,360)-180;
    j = find(abs(diff(lon_c))>180); for q = numel(j):-1:1, lon_c = [lon_c(1:j(q)) NaN lon_c(j(q)+1:end)]; lat_c = [lat_c(1:j(q)) NaN lat_c(j(q)+1:end)]; end
end
