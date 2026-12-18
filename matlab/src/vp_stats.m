function s = vp_stats(X, w, zm, kind)
% VP_STATS  Area-weighted statistics of X [M x Nt] over zone mask zm: mean/min/max/p5/p95 (+ %>=4 for Nvis).
    X = double(X(zm,:)); w = w(zm); W = repmat(w(:),1,size(X,2)); x = X(:); ww = W(:);
    m = ~isnan(x); s.mean = sum(x(m).*ww(m))/sum(ww(m)); s.min = min(x(m)); s.max = max(x(m));
    s.p5 = wq(x,ww,0.05); s.p95 = wq(x,ww,0.95);
    if nargin > 3 && strcmp(kind,'nvis')
        s.pct_ge4 = 100*sum(ww.*(x>=4))/sum(ww); s.worst_loc_ge4 = 100*min(mean(X>=4,2));
    end
end
function q = wq(x, w, p)
    m = ~isnan(x); x = x(m); w = w(m); if isempty(x), q = NaN; return; end
    [x,i] = sort(x); w = w(i); cw = (cumsum(w)-0.5*w)/sum(w);
    [cw,iu] = unique(cw); x = x(iu); q = interp1(cw, x, p, 'linear', 'extrap'); q = min(max(q,x(1)),x(end));
end
