function e2 = vp_subset(el, act)
    f = fieldnames(el); for k = 1:numel(f), e2.(f{k}) = el.(f{k})(act); end
end
