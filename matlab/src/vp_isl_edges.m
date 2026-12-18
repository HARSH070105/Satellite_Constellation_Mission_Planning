function E = vp_isl_edges(el, shells, mode)
    N = numel(el.a); E = zeros(0,2);
    key = @(sh,pl,sl) find(el.shell==sh & el.plane==pl & el.slot==sl,1)-1;
    for si = 0:numel(shells)-1
        sh = shells(si+1); planes = unique(el.plane(el.shell==si))';
        for kk = 1:numel(planes)
            for s = 0:sh.S-1
                i = key(si,planes(kk),s); E(end+1,:) = [i key(si,planes(kk),mod(s+1,sh.S))]; %#ok<AGROW>
                if strcmp(mode,'pair') && mod(kk-1,2)==0 && kk<numel(planes)
                    E(end+1,:) = [i key(si,planes(kk+1),s)]; %#ok<AGROW>
                elseif strcmp(mode,'grid') && (kk<numel(planes) || sh.span>=359.9)
                    E(end+1,:) = [i key(si,planes(mod(kk,numel(planes))+1),s)]; %#ok<AGROW>
                end
            end
        end
    end
end
