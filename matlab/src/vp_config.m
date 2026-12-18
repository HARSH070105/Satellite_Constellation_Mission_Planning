function cfg = vp_config()
% VP_CONFIG  Central configuration: constants + all constellations (proposed + comparison).
%   Shell fields: name,P,S,h (km),inc (deg; NaN => sun-synchronous),F (Walker phasing),
%                 span (RAAN spread deg: 360 delta / 180 star), ltan (per-plane LTAN hours or []).
    c.Re = 6378.137; c.mu = 398600.4418; c.J2 = 1.08262668e-3; c.we = 7.2921150e-5;
    c.c = 299792.458; c.f_L1 = 1.57542e9; c.sun_rate = 2*pi/(365.2422*86400);
    cfg.const = c;

    % ---- PROPOSED: TRISHELL  (222 operational + 28 spares = 250) -------------------------
    %  SSO  3x18 @1430 km  LTAN 06/10/14h (Walker-star spread)  -> polar + India day-parts
    %  MID  8x16 @1400 km  55 deg, F=3                          -> 55N..20S band
    %  LOW  4x10 @1370 km  25 deg, F=1 (F=0,2 COLLIDE)          -> India / equatorial density
    %  Shells stacked 30 km apart: no two shells ever share an orbit radius.
    cfg.proposed = [ mk('SSO',3,18,1430,NaN,1,180,[6 10 14]); ...
                     mk('MID',8,16,1400,55,3,360,[]); ...
                     mk('LOW',4,10,1370,25,1,360,[]) ];
    cfg.n_spares = 28;

    % ---- COMPARISONS ------------------------------------------------------------------------
    % Vyomic: 10x10 and 12x12 @1250 km.  Inclination/phasing NOT specified -> default 70 deg, F=1 (assumption; sweep it!)
    cfg.vyomic_a = @(inc) mk('VYO-A',10,10,1250,inc,1,360,[]);   % given: 38 deg
    cfg.vyomic_b = @(inc) mk('VYO-B',12,12,1250,inc,1,360,[]);   % given: 65 deg
    % Vyomic ARCHITECTURE = both together: 10x10 + 12x12 = 244 satellites. Inclinations 38 (10x10) / 65 (12x12) are given; phasing F=1 is assumed.
    cfg.vyomic_244 = @(ia,ib) [mk('VYO-A',10,10,1250,ia,1,360,[]); mk('VYO-B',12,12,1250,ib,1,360,[])];
    cfg.vyomic_best = [38 65];   % GIVEN by the user: 10x10 @38 deg, 12x12 @65 deg
    % Xona: 12 planes @53 deg + 6 planes @97 deg, 1080 km. Sats/plane NOT public in what we have:
    % ASSUMED 14 and 15 so the total equals the 258 in the FCC grant.
    cfg.xona = [ mk('XONA-MID',12,14,1080,53,1,360,[]); mk('XONA-POL',6,15,1080,97,1,180,[]) ];
    % Previous Baseline-200 baseline from the old code (200/10/4 @1250, 70 deg)
    cfg.old200 = mk('OLD200',10,20,1250,70,4,360,[]);

    % ---- simulation / evaluation settings ---------------------------------------------------
    cfg.sim.dt = 180; cfg.sim.dur = 24*3600;       % 24 h @ 3 min (non-repeating geometry sampled over a full day)
    cfg.sim.pdop_max = 6;
    cfg.sim.masks = [10 12.5 15];
    cfg.gs.lat = 13.03; cfg.gs.lon = 77.57; cfg.gs.mask = 10;   % Bengaluru
    cfg.isl.rmax = 6500; cfg.isl.clear = 100;                    % km
    cfg.isl.f_GHz = 26; cfg.isl.Pt_W = 10; cfg.isl.G_dBi = 32;
    cfg.uere_m = 1.04;                                           % 1-sigma UERE (clock/orbit/iono/tropo/rx budget from the original study)
    % PNT link budget (assumed, from the original study) and ISL data-dissemination assumptions
    cfg.pnt.eirp_dBW = 14; cfg.pnt.rx_gain_dBi = 0; cfg.pnt.atm_loss_dB = 0.5; cfg.pnt.impl_loss_dB = 1.5; cfg.pnt.N0_dBW_Hz = -204;
    cfg.isl.t_contact_s = 60;      % GS single-beam contact: acquisition + slew + hand-over  [s]  (ASSUMED)
    cfg.isl.msg_MB = 5;            % ephemeris/clock/nav-message upload per satellite        [MB] (ASSUMED)
    cfg.isl.gs_rate_Mbps = 10;     % GS <-> satellite feeder rate                             [Mbps] (ASSUMED)
    cfg.isl.isl_rate_Mbps = 16;    % ISL rate at the 6500 km range limit (link budget in run_all)
    cfg.isl.t_proc_s = 1;          % per-hop store-and-forward processing                    [s]  (ASSUMED)
    cfg.sat.mass_kg = 150; cfg.sat.B = 50;                       % mass, ballistic coeff m/(Cd A) [kg/m2]
end

function s = mk(name,P,S,h,inc,F,span,ltan)
    s = struct('name',name,'P',P,'S',S,'h',h,'inc',inc,'F',F,'span',span,'ltan',{ltan});
end
