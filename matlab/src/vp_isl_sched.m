function S = vp_isl_sched(el, ISL, cfg)
% VP_ISL_SCHED  Data-dissemination timing for ONE single-beam ground station.
%   The GS talks to ONE satellite at a time. Each contact costs  t_c = t_contact + msg/gs_rate  (assumed numbers in cfg.isl).
%   (a) NO ISL : the GS must visit every satellite itself (greedy: serve the visible, not-yet-updated satellite closest to setting).
%   (b) WITH ISL: the GS contacts k gateway satellites one after the other; each gateway floods the message over the ISL graph,
%       one hop costs  t_hop = msg/isl_rate + range/c + t_proc  (a satellite forwards on all its terminals at once).
%       Update time of a satellite = min over gateways j of ( j*t_c + hops_j * t_hop );  completion = max over satellites.
    c = cfg.const; N = numel(el.a); I = cfg.isl;
    tc = I.t_contact_s + I.msg_MB*8/I.gs_rate_Mbps; thop = I.msg_MB*8/I.isl_rate_Mbps + I.rmax/c.c + I.t_proc_s;
    S.t_contact = tc; S.t_hop = thop;
    % ---- (a) direct sequential contacts over 24 h
    [up,~,~] = vp_userframe(cfg.gs.lat,cfg.gs.lon); gsp = c.Re*up; dt = 30; tt = 0:dt:86400;
    pos = vp_propagate(el,tt,c); done = false(N,1); tdone = nan(N,1); t = 0; k = 1;
    while t < 86400 && ~all(done)
        k = min(numel(tt), round(t/dt)+1); P = pos(:,:,k); d = P-gsp; rg = sqrt(sum(d.^2,2)); sinel = (d*up')./rg;
        cand = find(~done & sinel >= sind(cfg.gs.mask));
        if isempty(cand), t = t+dt; continue; end
        [~,q] = min(sinel(cand)); i = cand(q); t = t+tc; done(i) = true; tdone(i) = t;
    end
    S.direct_t = sort(tdone(~isnan(tdone))); S.direct_frac24 = mean(done); S.direct_all_s = max(tdone);
    if ~all(done), S.direct_all_s = Inf; end
    % ---- (b) via ISL, epoch-1 snapshot of each topology, k = 1..4 gateways
    fn = {'x2fixed','x3fixed','x3fixed_1','x4fixed'}; S.topo = {'2 fixed','3 fixed','3 fixed + 1 temp','4 fixed'}; S.kmax = 4;
    S.arr = cell(4,4); S.t_done = nan(4,4); S.reach = zeros(4,1); S.hops = nan(4,4);
    for q = 1:4
        sn = ISL.(fn{q}).snap; E = [sn.efix; sn.edyn]+1; G = graph(E(:,1),E(:,2),[],N); H = distances(G);   % hop matrix
        vis = sn.vis(:); S.reach(q) = 100*mean(any(isfinite(H(vis,:)),1));
        chosen = []; arr = inf(1,N);
        for kk = 1:4
            best = inf; bi = 0;
            for v = vis'
                if any(v==chosen), continue; end
                a = min(arr, kk*tc + H(v,:)*thop); fa = isfinite(a); m = 1e6*sum(~fa) + max(a(fa));
                if m < best, best = m; bi = v; end
            end
            if bi == 0, break; end
            chosen(end+1) = bi; arr = min(arr, kk*tc + H(bi,:)*thop); %#ok<AGROW>
            S.arr{q,kk} = arr; fa = isfinite(arr); S.t_done(q,kk) = max(arr(fa)); hh = min(H(chosen,:),[],1); S.hops(q,kk) = max(hh(isfinite(hh)));
        end
    end
end
