function H = vp_phasing(el, g, c, t)
% VP_PHASING  Greedy launch ordering, one launch = one orbital plane, maximising coverage-fill per satellite.
%   Stage 1 (first 5 launches): India fill. Stage 2 (launches 6-9): core band 55N..20S. Stage 3: extended band 70N..70S.
%   fill = mean over region/time of min(Nvis,4)/4 averaged over 10 and 15 deg masks.
    planes = el.plane; P = max(planes)+1; w = vp_weights(g);
    Z.india = vp_zone(g,'india'); Z.core = vp_zone(g,'core'); Z.ext = vp_zone(g,'ext');
    order = []; remaining = 0:P-1; H = struct('step',{},'plane',{},'sats',{},'stage',{},'india10',{},'india15',{},'core10',{},'core15',{},'ext10',{},'ext15',{},'mean_india10',{},'mean_india15',{});
    while ~isempty(remaining)
        if numel(order)<5, st='india'; elseif numel(order)<9, st='core'; else, st='ext'; end
        best = -inf;
        for cnd = remaining
            m = metr([order cnd]); sc = 0.5*(m.(st+"10_fill")+m.(st+"15_fill"))/m.sats;
            if sc > best, best = sc; bc = cnd; bm = m; end
        end
        order(end+1) = bc; remaining(remaining==bc) = []; %#ok<AGROW>
        h.step = numel(order); h.plane = bc; h.sats = bm.sats; h.stage = st;
        h.india10 = bm.india10_p4; h.india15 = bm.india15_p4; h.core10 = bm.core10_p4; h.core15 = bm.core15_p4;
        h.ext10 = bm.ext10_p4; h.ext15 = bm.ext15_p4; h.mean_india10 = bm.india10_mean; h.mean_india15 = bm.india15_mean;
        H(end+1) = h; %#ok<AGROW>
        fprintf('  %2d +plane %2d sats=%3d [%s] India>=4 @10/15: %5.1f/%5.1f (mean %.1f/%.1f) | core %5.1f/%5.1f | ext %5.1f/%5.1f\n', ...
            h.step,bc,h.sats,st,h.india10,h.india15,h.mean_india10,h.mean_india15,h.core10,h.core15,h.ext10,h.ext15);
    end
    function m = metr(sel)
        act = ismember(planes, sel); m.sats = sum(act);
        for mk = [10 15]
            r = vp_eval(el, g.lat, g.lon, t, mk, c, struct('dop',false,'doppler',false,'active',act));
            for z = {'india','core','ext'}
                zm = Z.(z{1}); X = double(r.nvis(zm,:)); ww = w(zm)/sum(w(zm));
                m.(sprintf('%s%d_fill',z{1},mk)) = mean(min(X,4)/4,2)'*ww;
                m.(sprintf('%s%d_p4',z{1},mk)) = 100*mean(X>=4,2)'*ww;
                m.(sprintf('%s%d_mean',z{1},mk)) = mean(X,2)'*ww;
            end
        end
    end
end
