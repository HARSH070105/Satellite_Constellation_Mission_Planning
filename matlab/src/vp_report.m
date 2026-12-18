function T = vp_report(cfg, g, w, r, mask, name)
% VP_REPORT  Legacy-style FoM summary table (Average / Min / Max / P95 / P5 over Time x Latitude x Longitude, area-weighted)
%   plus availability and PDOP by latitude band.  Arrows: up = higher is better, down = lower is better.
    c = cfg.const; gm = ~g.india; zc = vp_zone(g,'core'); zg = vp_zone(g,'global');
    avail = double(r.nvis>=4 & r.pdop<=cfg.sim.pdop_max);
    fprintf('\n--- %s : FIGURES OF MERIT (mask %g deg, UERE %.2f m, global area-weighted over time x lat x lon) ---\n', name, mask, cfg.uere_m);
    a = vp_stats(avail,w,zg); ac = vp_stats(avail,w,zc);
    fprintf('  Availability (N>=4 & PDOP<=%g) [↑]: global %.3f %% | core 20S-55N %.3f %%\n', cfg.sim.pdop_max, 100*a.mean, 100*ac.mean);
    fprintf('  %-16s | %8s | %8s | %8s | %8s | %8s\n','FoM (better)','Average','Min','Max','95th Pct','5th Pct');
    fprintf('  -----------------+----------+----------+----------+----------+----------\n');
    hpe = 1.7308*r.hdop*cfg.uere_m; vpe = 1.96*r.vdop*cfg.uere_m;
    rows = {'N_vis [-]  (↑)', double(r.nvis); 'GDOP [-]   (↓)', r.gdop; 'PDOP [-]   (↓)', r.pdop; 'HDOP [-]   (↓)', r.hdop; 'VDOP [-]   (↓)', r.vdop; 'TDOP [-]   (↓)', r.tdop; 'HPE_95 [m] (↓)', hpe; 'VPE_95 [m] (↓)', vpe};
    T = zeros(size(rows,1),5);
    for k = 1:size(rows,1)
        s = vp_stats(rows{k,2},w,zg); T(k,:) = [s.mean s.min s.max s.p95 s.p5];
        fprintf('  %-16s | %8.2f | %8.2f | %8.2f | %8.2f | %8.2f\n', rows{k,1}, T(k,:));
    end
    d = vp_stats(r.maxdop,w,zg); dd = vp_stats(r.maxdopdot,w,zg);
    fprintf('  Max |Doppler| [kHz] (↓): %.1f   |   max Doppler rate [Hz/s] (↓): %.0f\n', d.max/1e3, dd.max);
    sinel = sind(mask); rr = (-c.Re*sinel + sqrt((c.Re*sinel)^2 + (c.Re+max([cfg.proposed.h]))^2 - c.Re^2));   % slant range at the mask, lowest shell
    lam = c.c*1e3/c.f_L1; fspl = 20*log10(4*pi*rr*1e3/lam);
    fprintf('  C/N0 at mask-edge (%.0f km slant) [↑]: %.1f dB-Hz (EIRP %g dBW, assumed)\n', rr, cfg.pnt.eirp_dBW+cfg.pnt.rx_gain_dBi-fspl-cfg.pnt.atm_loss_dB-cfg.pnt.impl_loss_dB-cfg.pnt.N0_dBW_Hz, cfg.pnt.eirp_dBW);
    fprintf('  PDOP by latitude band [↓]:\n');
    bands = {'Equatorial (|lat|<=20)',abs(g.lat)<=20; 'Mid-latitude (20-55)',abs(g.lat)>20&abs(g.lat)<=55; 'High-latitude (55-70)',abs(g.lat)>55&abs(g.lat)<=70; 'Polar (>70)',abs(g.lat)>70};
    for k = 1:size(bands,1)
        m = gm & bands{k,2}; s = vp_stats(r.pdop,w,m); sn = vp_stats(r.nvis,w,m,'nvis');
        fprintf('    %-24s: Avg %.2f | P95 %.2f | Max %.2f || N_vis mean %.1f min %d\n', bands{k,1}, s.mean, s.p95, s.max, sn.mean, sn.min);
    end
end
