function S = vp_spares(el, g, c, cfg)
% VP_SPARES  (1) coverage vs number of simultaneous random satellite failures; (2) outstanding-failure Monte-Carlo with
%   on-orbit in-plane spares (45 d to restore) + annual replenishment launch; (3) delta-V to slide a spare into a failed slot.
    rng(42); N = numel(el.a); t = 0:300:12*3600-300; w = vp_weights(g); core = vp_zone(g,'core'); ind = vp_zone(g,'india');
    fprintf('  failures | @10deg: min  %%>=4(worst) India | @15deg: min  %%>=4(worst)  avgNvis\n');
    S.deg = struct('k',{},'min10',{},'p4_10',{},'min15',{},'p4_15',{},'mean15',{});
    for k = [0 3 6 10 15 22 30]
        reps = 6; if k==0, reps = 1; end
        a10=[]; b10=[]; a15=[]; b15=[]; m15=[];
        for q = 1:reps
            act = true(N,1); act(randperm(N,k)) = false;
            for mk = [10 15]
                r = vp_eval(el,g.lat,g.lon,t,mk,c,struct('dop',false,'doppler',false,'active',act));
                X = double(r.nvis(core,:)); ww = w(core)/sum(w(core)); p4 = 100*mean(X>=4,2)'*ww;
                if mk==10, a10(end+1)=min(X(:)); b10(end+1)=p4; else, a15(end+1)=min(X(:)); b15(end+1)=p4; m15(end+1)=mean(X,2)'*ww; end %#ok<AGROW>
            end
        end
        S.deg(end+1) = struct('k',k,'min10',min(a10),'p4_10',min(b10),'min15',min(a15),'p4_15',min(b15),'mean15',mean(m15));
        fprintf('  %8d | %9d %12.2f        | %9d %12.2f %8.2f\n',k,min(a10),min(b10),min(a15),min(b15),mean(m15));
    end
    fprintf('  Outstanding-failure Monte-Carlo (10 yr, 1500 runs): per-sat failure rate / in-orbit spares -> p99 worst simultaneous outstanding\n');
    for lam = [0.02 0.04 0.08]
        for ns = [0 15 28]
            worst = zeros(1500,1);
            for rr = 1:1500
                nf = poissrnd_local(lam*N*10); tf = sort(rand(nf,1)*3650); spares = ns; last = 0; ends = zeros(0,1); wmax = 0;
                for x = tf'
                    if floor(x/365) > last, last = floor(x/365); spares = ns; end
                    if spares>0, spares = spares-1; e = x+45; else, e = max((floor(x/365)+1)*365, x+180); end
                    ends = [ends(ends > x); e]; wmax = max(wmax, numel(ends)); %#ok<AGROW>
                end
                worst(rr) = wmax;
            end
            fprintf('    lam=%.2f spares=%2d : p50 %g  p95 %g  p99 %g\n', lam, ns, median(worst), sorted_p(worst,95), sorted_p(worst,99));
        end
    end
    fprintf('  Slot-recovery delta-V (two-burn drift, in-plane spare):\n');
    shells = cfg.proposed; S.phase = [];
    for i = 1:numel(shells)
        a = c.Re+shells(i).h; n = sqrt(c.mu/a^3); slot = 360/shells(i).S;
        for days = [15 30 60]
            dphi = deg2rad(slot/2); da = dphi/(1.5*n*days*86400/a); dv = n*da*1e3;
            fprintf('    %-4s shift %.1f deg in %2d d : da %.2f km, dv %.2f m/s\n', shells(i).name, slot/2, days, da, dv);
            S.phase(end+1,:) = [i slot/2 days da dv]; %#ok<AGROW>
        end
    end
end
function n = poissrnd_local(lam)
    L = exp(-min(lam,700)); if lam > 700, n = round(lam + sqrt(lam)*randn); return; end
    k = 0; p = 1; while p > L, k = k+1; p = p*rand; end, n = k-1;
end
function p = sorted_p(x,q), x = sort(x); p = x(max(1,ceil(q/100*numel(x)))); end
