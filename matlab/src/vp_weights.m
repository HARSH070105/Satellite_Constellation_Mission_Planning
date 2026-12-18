function w = vp_weights(g)
% Area weights for equal-area points; uniform weights for India-box points (each zone is renormalised in vp_stats).
    w = g.w + double(g.india)/sum(g.india);
end
