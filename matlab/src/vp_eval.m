function r = vp_eval(el, lat, lon, t, mask_deg, c, opts)
% VP_EVAL  Per user point x epoch: Nvis, DOPs, max |Doppler| [Hz] and Doppler rate [Hz/s] over visible satellites.
%   opts.dop (true) | opts.doppler (true) | opts.active (logical [N x 1] to drop failed sats)
    if nargin < 7, opts = struct(); end
    dop = ~isfield(opts,'dop') || opts.dop; dpl = ~isfield(opts,'doppler') || opts.doppler;
    if isfield(opts,'active') && ~isempty(opts.active), el = vp_subset(el, opts.active); end
    M = numel(lat); Nt = numel(t);
    [up,east,north] = vp_userframe(lat, lon); Pu = c.Re*up;
    sm = sind(mask_deg); lam = c.c*1e3/c.f_L1;
    [pos,vel] = vp_propagate(el, t, c);
    if dpl, [~,vel2] = vp_propagate(el, t+1, c); end
    r.nvis = zeros(M,Nt,'int16');
    for f = {'pdop','hdop','vdop','tdop','gdop','maxdop','maxdopdot'}, r.(f{1}) = nan(M,Nt); end
    warning('off','MATLAB:singularMatrix'); warning('off','MATLAB:nearlySingularMatrix');
    for k = 1:Nt
        S = pos(:,:,k); V = vel(:,:,k);
        dx = S(:,1)' - Pu(:,1); dy = S(:,2)' - Pu(:,2); dz = S(:,3)' - Pu(:,3);
        rg = sqrt(dx.^2+dy.^2+dz.^2); ux = dx./rg; uy = dy./rg; uz = dz./rg;
        U = ux.*up(:,1)+uy.*up(:,2)+uz.*up(:,3);
        vis = U >= sm; nv = sum(vis,2); r.nvis(:,k) = nv;
        if dpl
            rr = (ux.*V(:,1)'+uy.*V(:,2)'+uz.*V(:,3)')*1e3;
            r.maxdop(:,k) = max(abs(rr).*vis,[],2)/lam;
            S2 = S + V; d2x = S2(:,1)'-Pu(:,1); d2y = S2(:,2)'-Pu(:,2); d2z = S2(:,3)'-Pu(:,3);
            r2 = sqrt(d2x.^2+d2y.^2+d2z.^2); V2 = vel2(:,:,k);
            rr2 = (d2x./r2.*V2(:,1)'+d2y./r2.*V2(:,2)'+d2z./r2.*V2(:,3)')*1e3;
            r.maxdopdot(:,k) = max(abs(rr2-rr).*vis,[],2)/lam;
        end
        if dop
            e = ux.*east(:,1)+uy.*east(:,2)+uz.*east(:,3); n = ux.*north(:,1)+uy.*north(:,2)+uz.*north(:,3);
            w = double(vis); ok = find(nv >= 4);
            if isempty(ok), continue; end
            e=e(ok,:); n=n(ok,:); Uo=U(ok,:); w=w(ok,:);
            A = zeros(4,4,numel(ok));
            A(1,1,:)=sum(w.*e.*e,2); A(1,2,:)=sum(w.*e.*n,2); A(1,3,:)=sum(w.*e.*Uo,2); A(1,4,:)=-sum(w.*e,2);
            A(2,2,:)=sum(w.*n.*n,2); A(2,3,:)=sum(w.*n.*Uo,2); A(2,4,:)=-sum(w.*n,2);
            A(3,3,:)=sum(w.*Uo.*Uo,2); A(3,4,:)=-sum(w.*Uo,2); A(4,4,:)=sum(w,2);
            A(2,1,:)=A(1,2,:); A(3,1,:)=A(1,3,:); A(4,1,:)=A(1,4,:); A(3,2,:)=A(2,3,:); A(4,2,:)=A(2,4,:); A(4,3,:)=A(3,4,:);
            Q = pageinv(A); q = [squeeze(Q(1,1,:)) squeeze(Q(2,2,:)) squeeze(Q(3,3,:)) squeeze(Q(4,4,:))];
            bad = any(~isfinite(q),2) | any(q<0,2); q(bad,:) = NaN;
            r.hdop(ok,k)=sqrt(q(:,1)+q(:,2)); r.vdop(ok,k)=sqrt(q(:,3)); r.pdop(ok,k)=sqrt(q(:,1)+q(:,2)+q(:,3));
            r.tdop(ok,k)=sqrt(q(:,4)); r.gdop(ok,k)=sqrt(sum(q,2));
        end
    end
end
