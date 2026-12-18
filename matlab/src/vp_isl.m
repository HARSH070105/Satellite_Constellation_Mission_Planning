function R = vp_isl(el, shells, t, topo, cfg)
% VP_ISL  RF ISL topology: hops and path length from ONE ground station to all satellites.
%   topo: '2fixed' ring | '3fixed' paired-plane | '3fixed+1' paired + 1 temporary | '4fixed' full grid
%   A cross-plane link uses a terminal on BOTH ends, so 3 fixed terminals => planes are paired (2k<->2k+1).
%   The 4th (temporary) terminal is re-pointed every epoch (greedy: link that best shortens GS->sat hop depth).
    c = cfg.const; N = numel(el.a); pos = vp_propagate(el,t,c);
    switch topo, case '2fixed', mode='ring'; case '4fixed', mode='grid'; otherwise, mode='pair'; end
    E = vp_isl_edges(el, shells, mode); deg = accumarray([E(:,1);E(:,2)]+1,1,[N 1]); free0 = max(0,4-deg);
    [up,~,~] = vp_userframe(cfg.gs.lat, cfg.gs.lon); gsp = c.Re*up;
    R = struct('reach',[],'hop_max',[],'hop_mean',[],'km_max',[],'ms_max',[],'n_gs',[],'n_dyn',[],'fixed_up',[]);
    for k = 1:numel(t)
        P = pos(:,:,k); ok = link_ok(P,E(:,1)+1,E(:,2)+1,cfg.isl.rmax,cfg.isl.clear);
        ee = E(ok,:); dist = sqrt(sum((P(ee(:,1)+1,:)-P(ee(:,2)+1,:)).^2,2));
        dg = P-gsp; rg = sqrt(sum(dg.^2,2)); vis = find((dg*up')./rg >= sind(cfg.gs.mask));
        xi = []; xj = []; xd = []; nd = 0; free = free0;
        if strcmp(topo,'3fixed+1')
            for rd = 1:3
                hop = hops(N, ee, xi, xj, vis, rg);
                fr = find(free>0); if numel(fr)<2, break; end
                Q = P(fr,:); D = sqrt((Q(:,1)-Q(:,1)').^2+(Q(:,2)-Q(:,2)').^2+(Q(:,3)-Q(:,3)').^2);
                [iu,ju] = find(triu(D<=cfg.isl.rmax,1)); a = fr(iu); b = fr(ju);
                okc = link_ok(P,a,b,cfg.isl.rmax,cfg.isl.clear); a=a(okc); b=b(okc);
                hh = hop; hh(isinf(hh)) = 1e3; gain = abs(hh(a)-hh(b))-1; [~,ord] = sort(gain,'descend');
                for q = ord'
                    if gain(q) <= 0, break; end
                    if free(a(q))<=0 || free(b(q))<=0, continue; end
                    free(a(q))=free(a(q))-1; free(b(q))=free(b(q))-1;
                    xi(end+1)=a(q)-1; xj(end+1)=b(q)-1; xd(end+1)=norm(P(a(q),:)-P(b(q),:)); nd=nd+1; %#ok<AGROW>
                end
            end
        end
        ii = [ee(:,1); xi(:); (N)*ones(numel(vis),1)]+1; jj = [ee(:,2); xj(:); vis-1]+1; dd = [dist; xd(:); rg(vis)];
        G = graph(ii,jj,dd,N+1); Gu = graph(ii,jj,ones(size(dd)),N+1);
        hp = distances(Gu,N+1); hp = hp(1:N); dk = distances(G,N+1); dk = dk(1:N); rch = isfinite(hp);
        if k == 1, R.snap = struct('pos',P,'efix',ee,'edyn',[xi(:) xj(:)],'hop',hp,'gs',gsp,'vis',vis,'ii',ii,'jj',jj,'dd',dd); end
        R.reach(end+1) = mean(rch); R.hop_max(end+1) = max(hp(rch)); R.hop_mean(end+1) = mean(hp(rch));
        R.km_max(end+1) = max(dk(rch)); R.ms_max(end+1) = max(dk(rch))/c.c*1e3; R.n_gs(end+1) = numel(vis); R.n_dyn(end+1) = nd; R.fixed_up(end+1) = 100*mean(ok);
    end
end

function hop = hops(N, ee, xi, xj, vis, rg)
    ii = [ee(:,1); xi(:); N*ones(numel(vis),1)]+1; jj = [ee(:,2); xj(:); vis-1]+1;
    Gu = graph(ii,jj,ones(numel(ii),1),N+1); h = distances(Gu,N+1); hop = h(1:N)';  hop = hop(:);
end

function ok = link_ok(P, i, j, rmax, clear)
    Re = 6378.137; p1 = P(i,:); p2 = P(j,:); d = p2-p1; L = sqrt(sum(d.^2,2));
    tau = min(max(-sum(p1.*d,2)./max(L.^2,1e-9),0),1); rmin = sqrt(sum((p1+tau.*d).^2,2));
    ok = (rmin >= Re+clear) & (L <= rmax);
end

