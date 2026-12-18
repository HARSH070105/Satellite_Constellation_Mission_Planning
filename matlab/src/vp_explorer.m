function fig = vp_explorer(varargin)
% VP_EXPLORER  Interactive mission explorer (dark dashboard, same look as the original LEO-PNT explorer):
%   3D globe + constellation + LOS rays + orbit rings + tracking stations + ISL links, polar skyplot with satellite labels,
%   live DOP / HPE / C-N0 / Doppler readout, time slider + Play, user-location presets or custom lat/lon, elevation mask,
%   constellation selector (TRISHELL / Xona 258 / Vyomic 244 / Baseline-200).
%   vp_explorer                        launch the GUI
%   vp_explorer('Snapshot','a.png')    headless: render one frame to PNG and exit (used by the tests)
%   Options: 'Constellation' (1-4), 'Mask', 'Epoch' (index), 'Snapshot'.
    p = inputParser; addParameter(p,'Constellation',1); addParameter(p,'Mask',10); addParameter(p,'Epoch',1); addParameter(p,'Snapshot',''); parse(p,varargin{:}); o = p.Results;
    cfg = vp_config(); c = cfg.const; ST = vp_stations(); headless = ~isempty(o.Snapshot); dt = 120; t_vec = 0:dt:86400-dt; Nt = numel(t_vec);
    CN = {'TRISHELL (222 + 28 spares)','Xona 258 (assumed split)','Vyomic 244 (38/65 deg)','Baseline-200 (old Walker 200/10/4)'};
    CS = {cfg.proposed, cfg.xona, cfg.vyomic_244(cfg.vyomic_best(1),cfg.vyomic_best(2)), cfg.old200};
    PRE = {'Bengaluru (13.0N, 77.6E)',13.03,77.57; 'New Delhi (28.6N, 77.2E)',28.61,77.21; 'London (51.5N, -0.1E)',51.51,-0.13; 'Equator (0N, 0E)',0,0; 'Svalbard (78.2N, 15.4E)',78.23,15.40; 'South Pole (-90S)',-89.9,0; 'Singapore (1.4N, 103.8E)',1.35,103.8; 'Sao Paulo (-23.5S, -46.6E)',-23.5,-46.6};
    S.ci = o.Constellation; S.mask = o.Mask; S.ti = min(max(1,o.Epoch),Nt); S.lat = PRE{1,2}; S.lon = PRE{1,3}; S.play = false; S.orbs = true; S.isl = false; S.stn = true; S.rot = false;
    fig = figure('Name','TRISHELL Interactive Mission Explorer','NumberTitle','off','Color',[0.06 0.08 0.12],'Position',[40 40 1500 880],'Visible',tern(headless,'off','on'),'CloseRequestFcn',@on_close);
    ax3 = axes('Parent',fig,'Position',[0.03 0.16 0.56 0.78],'Color',[0.03 0.04 0.07],'XColor','w','YColor','w','ZColor','w'); vp_earth(ax3,c.Re,true); hold(ax3,'on');
    stp = gobjects(numel(ST.lat),1); stx = gobjects(numel(ST.lat),1);
    for k = 1:numel(ST.lat), [u,~,~] = vp_userframe(ST.lat(k),ST.lon(k)); q = c.Re*1.004*u; stp(k) = plot3(ax3,q(1),q(2),q(3),'d','MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor',[0.2 0.2 0.2]); stx(k) = text(ax3,q(1)*1.05,q(2)*1.05,q(3)*1.05,[' ' strtok(ST.name{k},' (')],'Color',[0.85 0.95 1],'FontSize',7); end
    h_user = scatter3(ax3,0,0,0,150,[1 .85 .1],'^','filled','MarkerEdgeColor','k'); h_los = plot3(ax3,NaN,NaN,NaN,'-','Color',[0.2 1 0.55],'LineWidth',1.4); h_isl = plot3(ax3,NaN,NaN,NaN,'-','Color',[1 0.55 0.15],'LineWidth',1.1);
    h_sats = []; h_orb = []; sky = struct(); el = []; pos = []; vel = []; P = 0; pcol = []; ring = {};
    axis(ax3,'equal'); lim = 8800*1.15; xlim(ax3,[-lim lim]); ylim(ax3,[-lim lim]); zlim(ax3,[-lim lim]); view(ax3,[130 22]); grid(ax3,'on'); set(ax3,'GridColor',[0.25 0.3 0.4],'GridAlpha',0.35); camlight(ax3,'headlight');
    h_t3 = title(ax3,'','Color','w','FontSize',12,'FontWeight','bold'); xlabel(ax3,'ECEF X [km]'); ylabel(ax3,'ECEF Y [km]'); zlabel(ax3,'ECEF Z [km]');
    ax_sky = axes('Parent',fig,'Position',[0.64 0.50 0.32 0.43],'Color',[0.06 0.08 0.12],'XColor','none','YColor','none'); hold(ax_sky,'on'); axis(ax_sky,'equal'); xlim(ax_sky,[-1.18 1.18]); ylim(ax_sky,[-1.18 1.18]); th = linspace(0,2*pi,181);
    for er = [0 30 60], rr = (90-er)/90; plot(ax_sky,rr*cos(th),rr*sin(th),':','Color',[0.4 0.5 0.65]); text(ax_sky,0.03,rr+0.03,sprintf('%d°',er),'Color',[0.65 0.75 0.85],'FontSize',8); end
    plot(ax_sky,[-1 1],[0 0],':','Color',[0.35 0.45 0.55]); plot(ax_sky,[0 0],[-1 1],':','Color',[0.35 0.45 0.55]);
    text(ax_sky,0,1.09,'N','Color','w','HorizontalAlignment','center','FontWeight','bold'); text(ax_sky,1.1,0,'E','Color','w','HorizontalAlignment','center','FontWeight','bold'); text(ax_sky,0,-1.1,'S','Color','w','HorizontalAlignment','center','FontWeight','bold'); text(ax_sky,-1.1,0,'W','Color','w','HorizontalAlignment','center','FontWeight','bold');
    h_mring = plot(ax_sky,NaN,NaN,'--','Color',[1 0.4 0.3],'LineWidth',1.4); h_sky = scatter(ax_sky,NaN,NaN,75,[0.2 1 0.6],'filled','MarkerEdgeColor','w'); h_skt = gobjects(0); h_tsky = title(ax_sky,'','Color','w','FontSize',11,'FontWeight','bold');
    pnl = uipanel('Parent',fig,'Position',[0.63 0.16 0.34 0.29],'BackgroundColor',[0.09 0.12 0.17],'ForegroundColor','w','Title','Live PNT Performance Readout   (↑ higher better, ↓ lower better)','FontSize',10,'FontWeight','bold');
    h_info = uicontrol('Parent',pnl,'Style','text','Units','normalized','Position',[0.04 0.05 0.92 0.90],'BackgroundColor',[0.09 0.12 0.17],'ForegroundColor',[0.85 0.95 1],'FontName','Menlo','FontSize',10,'HorizontalAlignment','left','String','Initialising...');
    pc = uipanel('Parent',fig,'Position',[0.03 0.02 0.94 0.12],'BackgroundColor',[0.10 0.13 0.19],'ForegroundColor','w','Title','Simulation & Visualization Controls','FontSize',9.5,'FontWeight','bold'); bgc = [0.10 0.13 0.19];
    h_play = uicontrol('Parent',pc,'Style','pushbutton','Units','normalized','Position',[0.012 0.22 0.06 0.58],'String','Play','FontWeight','bold','FontSize',10,'BackgroundColor',[0.18 0.62 0.35],'ForegroundColor','w','Callback',@on_play);
    h_sl = uicontrol('Parent',pc,'Style','slider','Units','normalized','Position',[0.08 0.35 0.18 0.32],'Min',1,'Max',Nt,'Value',S.ti,'SliderStep',[1/(Nt-1) 10/(Nt-1)],'Callback',@on_slider);
    h_tl = uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.08 0.03 0.18 0.28],'BackgroundColor',bgc,'ForegroundColor','w','String','','FontSize',8.5);
    uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.275 0.56 0.09 0.28],'BackgroundColor',bgc,'ForegroundColor',[0.8 0.9 1],'String','Constellation:','HorizontalAlignment','left');
    uicontrol('Parent',pc,'Style','popupmenu','Units','normalized','Position',[0.275 0.14 0.15 0.38],'String',CN,'Value',S.ci,'Callback',@on_cons);
    uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.44 0.56 0.09 0.28],'BackgroundColor',bgc,'ForegroundColor',[0.8 0.9 1],'String','User Location:','HorizontalAlignment','left');
    uicontrol('Parent',pc,'Style','popupmenu','Units','normalized','Position',[0.44 0.14 0.14 0.38],'String',PRE(:,1),'Callback',@on_preset);
    uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.59 0.56 0.03 0.28],'BackgroundColor',bgc,'ForegroundColor','w','String','Lat'); h_la = uicontrol('Parent',pc,'Style','edit','Units','normalized','Position',[0.62 0.54 0.045 0.34],'String',num2str(S.lat),'Callback',@on_ll);
    uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.59 0.14 0.03 0.28],'BackgroundColor',bgc,'ForegroundColor','w','String','Lon'); h_lo = uicontrol('Parent',pc,'Style','edit','Units','normalized','Position',[0.62 0.12 0.045 0.34],'String',num2str(S.lon),'Callback',@on_ll);
    uicontrol('Parent',pc,'Style','text','Units','normalized','Position',[0.675 0.56 0.07 0.28],'BackgroundColor',bgc,'ForegroundColor',[0.8 0.9 1],'String','Elev Mask:');
    mv = [5 10 12.5 15]; uicontrol('Parent',pc,'Style','popupmenu','Units','normalized','Position',[0.675 0.16 0.07 0.36],'String',{'5 deg','10 deg','12.5 deg','15 deg'},'Value',max(1,find(mv==S.mask,1)),'Callback',@on_mask);
    uicontrol('Parent',pc,'Style','checkbox','Units','normalized','Position',[0.76 0.62 0.115 0.28],'BackgroundColor',bgc,'ForegroundColor','w','String','Orbital planes','Value',1,'Callback',@(s,~) tog('orbs',s));
    uicontrol('Parent',pc,'Style','checkbox','Units','normalized','Position',[0.76 0.33 0.115 0.28],'BackgroundColor',bgc,'ForegroundColor',[1 0.7 0.3],'String','ISL links (fixed)','Value',0,'Callback',@(s,~) tog('isl',s));
    uicontrol('Parent',pc,'Style','checkbox','Units','normalized','Position',[0.76 0.04 0.115 0.28],'BackgroundColor',bgc,'ForegroundColor','w','String','Auto-rotate','Value',0,'Callback',@(s,~) tog('rot',s));
    uicontrol('Parent',pc,'Style','checkbox','Units','normalized','Position',[0.88 0.62 0.115 0.28],'BackgroundColor',bgc,'ForegroundColor',[0.8 1 1],'String','Tracking stations','Value',1,'Callback',@(s,~) tog('stn',s));
    tmr = timer('ExecutionMode','fixedRate','Period',0.08,'TimerFcn',@on_tick);
    load_const(); update();
    if headless, drawnow; exportgraphics(fig,o.Snapshot,'Resolution',120); on_close(); fig = []; end

    function load_const()
        sh = CS{S.ci}; el = vp_build(sh,c); [pos,vel] = vp_propagate(el,t_vec,c); P = max(el.plane)+1; pcol = lines(P); ring = cell(P,1);
        if ~isempty(h_sats), delete(h_sats); end, if ~isempty(h_orb), delete(h_orb(isgraphics(h_orb))); end
        u = linspace(0,2*pi,181); h_orb = gobjects(P,1);
        for q = 0:P-1, i = find(el.plane==q,1); a = el.a(i); O = el.raan0(i); ci = cos(el.inc(i)); si = sin(el.inc(i)); ring{q+1} = [a*(cos(O)*cos(u)-sin(O)*sin(u)*ci); a*(sin(O)*cos(u)+cos(O)*sin(u)*ci); a*sin(u)*si]; h_orb(q+1) = plot3(ax3,NaN,NaN,NaN,'-','Color',[pcol(q+1,:) 0.35],'LineWidth',1); end
        h_sats = scatter3(ax3,pos(:,1,1),pos(:,2,1),pos(:,3,1),44,pcol(el.plane+1,:),'filled','MarkerEdgeColor','w','LineWidth',0.4);
        mode = 'pair'; S.E = vp_isl_edges(el,sh,mode)+1; lim2 = max(el.a)*1.15; xlim(ax3,[-lim2 lim2]); ylim(ax3,[-lim2 lim2]); zlim(ax3,[-lim2 lim2]);
    end
    function update()
        if ~isvalid(fig), return; end
        ti = S.ti; ts = t_vec(ti); Pp = pos(:,:,ti); V = vel(:,:,ti); [up,east,north] = vp_userframe(S.lat,S.lon); pu = c.Re*up;
        tg = c.we*ts; cg = cos(tg); sg = sin(tg);
        for q = 1:P, if S.orbs, r = ring{q}; set(h_orb(q),'XData',r(1,:)*cg+r(2,:)*sg,'YData',-r(1,:)*sg+r(2,:)*cg,'ZData',r(3,:),'Visible','on'); else, set(h_orb(q),'Visible','off'); end, end
        set(h_sats,'XData',Pp(:,1),'YData',Pp(:,2),'ZData',Pp(:,3)); set(h_user,'XData',pu(1),'YData',pu(2),'ZData',pu(3)); set([stp; stx],'Visible',tern(S.stn,'on','off'));
        d = Pp-pu; rg = sqrt(sum(d.^2,2)); ul = d./rg; U = ul*up'; E = ul*east'; N = ul*north'; elv = asind(min(1,max(-1,U))); az = mod(atan2d(E,N),360); vis = find(elv >= S.mask); nv = numel(vis);
        lx = nan(1,3*nv); ly = lx; lz = lx; for k = 1:nv, i = vis(k); lx(3*k-2:3*k-1) = [pu(1) Pp(i,1)]; ly(3*k-2:3*k-1) = [pu(2) Pp(i,2)]; lz(3*k-2:3*k-1) = [pu(3) Pp(i,3)]; end
        set(h_los,'XData',lx,'YData',ly,'ZData',lz);
        if S.isl
            a = S.E(:,1); b = S.E(:,2); dd = Pp(b,:)-Pp(a,:); L = sqrt(sum(dd.^2,2)); tau = min(max(-sum(Pp(a,:).*dd,2)./max(L.^2,1e-9),0),1); rmin = sqrt(sum((Pp(a,:)+tau.*dd).^2,2)); ok = rmin>=c.Re+cfg.isl.clear & L<=cfg.isl.rmax;
            a = a(ok); b = b(ok); X = [Pp(a,1) Pp(b,1) nan(numel(a),1)]'; Y = [Pp(a,2) Pp(b,2) nan(numel(a),1)]'; Z = [Pp(a,3) Pp(b,3) nan(numel(a),1)]'; set(h_isl,'XData',X(:),'YData',Y(:),'ZData',Z(:),'Visible','on');
        else, set(h_isl,'Visible','off'); end
        rm = (90-S.mask)/90; set(h_mring,'XData',rm*cos(th),'YData',rm*sin(th)); delete(h_skt(isgraphics(h_skt))); h_skt = gobjects(0);
        if nv>0, rs = (90-elv(vis))/90; sx = rs.*sind(az(vis)); sy = rs.*cosd(az(vis)); set(h_sky,'XData',sx,'YData',sy,'CData',pcol(el.plane(vis)+1,:));
            for k = 1:nv, h_skt(k) = text(ax_sky,sx(k)+0.03,sy(k)+0.03,sprintf('P%d-%d',el.plane(vis(k))+1,el.slot(vis(k))+1),'Color','w','FontSize',7.5); end
        else, set(h_sky,'XData',NaN,'YData',NaN); end
        gd = NaN; pd = NaN; hd = NaN; vd = NaN; td = NaN;
        if nv >= 4, H = [-E(vis) -N(vis) -U(vis) ones(nv,1)]; M = H'*H; if rcond(M) > 1e-10, Q = inv(M); hd = sqrt(Q(1,1)+Q(2,2)); vd = sqrt(Q(3,3)); pd = sqrt(Q(1,1)+Q(2,2)+Q(3,3)); td = sqrt(Q(4,4)); gd = sqrt(trace(Q)); end, end
        hpe = 1.7308*hd*cfg.uere_m; vpe = 1.96*vd*cfg.uere_m; lam = c.c*1e3/c.f_L1;
        if nv>0, mr = min(rg(vis)); fs = 20*log10(4*pi*mr*1e3/lam); cn = cfg.pnt.eirp_dBW+cfg.pnt.rx_gain_dBi-fs-cfg.pnt.atm_loss_dB-cfg.pnt.impl_loss_dB-cfg.pnt.N0_dBW_Hz; mel = max(elv(vis)); fd = max(abs(sum(ul(vis,:).*V(vis,:),2))*1e3/lam)/1e3; else, cn = NaN; mel = 0; fd = NaN; end
        sh = CS{S.ci}; set(h_info,'String',sprintf(['Constellation : %s\nShells        : %s\nUser Position : Lat %+6.2f | Lon %+7.2f deg\nVisible Sats  : %2d ↑ (mask %.1f deg, max el %.1f deg)\n' ...
            '----------------------------------------------------\nGDOP %5.2f ↓ | PDOP %5.2f ↓ | TDOP %5.2f ↓\nHDOP %5.2f ↓ | VDOP %5.2f ↓\nHPE95 %5.2f m ↓ | VPE95 %5.2f m ↓\nBest C/N0 %5.1f dB-Hz ↑ | Max Doppler %4.1f kHz ↓'], ...
            CN{S.ci}, strjoin(arrayfun(@(s) sprintf('%dx%d@%.0f',s.P,s.S,s.h),sh','UniformOutput',false),' + '), S.lat, S.lon, nv, S.mask, mel, gd, pd, td, hd, vd, hpe, vpe, cn, fd));
        set(h_tl,'String',sprintf('Time: %.1f min (epoch %d/%d)',ts/60,ti,Nt)); set(h_t3,'String',sprintf('%s | t = %.1f min | N_{vis} = %d | PDOP = %.2f',strtok(CN{S.ci},' ('),ts/60,nv,pd));
        set(h_tsky,'String',sprintf('User Skyplot (N_{vis} = %d, mask %.1f°)',nv,S.mask)); if S.rot, [a0,e0] = view(ax3); view(ax3,[a0+0.8 e0]); end
        drawnow limitrate;
    end
    function on_play(s,~), S.play = ~S.play; if S.play, set(s,'String','Pause','BackgroundColor',[0.8 0.3 0.25]); start(tmr); else, set(s,'String','Play','BackgroundColor',[0.18 0.62 0.35]); stop(tmr); end, end
    function on_tick(~,~), if ~isvalid(fig), stop(tmr); return; end, S.ti = mod(S.ti,Nt)+1; set(h_sl,'Value',S.ti); update(); end
    function on_slider(s,~), S.ti = max(1,min(Nt,round(s.Value))); update(); end
    function on_cons(s,~), S.ci = s.Value; load_const(); update(); end
    function on_preset(s,~), S.lat = PRE{s.Value,2}; S.lon = PRE{s.Value,3}; set(h_la,'String',num2str(S.lat)); set(h_lo,'String',num2str(S.lon)); update(); end
    function on_ll(~,~), la = str2double(h_la.String); lo = str2double(h_lo.String); if ~isnan(la) && abs(la)<=90, S.lat = la; end, if ~isnan(lo) && abs(lo)<=180, S.lon = lo; end, update(); end
    function on_mask(s,~), S.mask = mv(s.Value); update(); end
    function tog(f,s), S.(f) = logical(s.Value); update(); end
    function on_close(~,~), try, stop(tmr); delete(tmr); catch, end, delete(fig); end
end
function v = tern(c,a,b), if c, v = a; else, v = b; end, end
