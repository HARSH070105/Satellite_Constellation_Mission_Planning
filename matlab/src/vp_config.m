function cfg = vp_config()
% VP_CONFIG  Central configuration: constants + all constellations (proposed + comparison).
%   Shell fields: name,P,S,h (km),inc (deg; NaN => sun-synchronous),F (Walker phasing),
%                 span (RAAN spread deg: 360 delta / 180 star), ltan (per-plane LTAN hours or []), raan_off / phase_off (deg),
%                 custom (Nx2 [raan_deg arg_lat_deg] explicit satellites, or []; overrides P,S,F).  See also vp_load_config (JSON files).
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
    % staged deployment (report 'Phased deployment'): 1 MVP = LOW x4 + MID x2 (72) | 2 = + MID x2 (104) | 3 = + MID x4 (168) | 4 = + SSO x3 (222). 'keep' = 0-based planes kept.
    mid = cfg.proposed(2); low = cfg.proposed(3);
    mid1 = mid; mid1.keep = [1 3]; mid2 = mid; mid2.keep = [1 3 5 7];
    cfg.trishell_p1 = [mid1; low]; cfg.trishell_p2 = [mid2; low]; cfg.trishell_p3 = [mid; low];

    % ---- OTHER SYSTEMS (also available as JSON in web/constellations) -------------------------
    % GPS: nominal 24-slot constellation as 24/6/1 Walker delta, 55 deg, 20180 km (real: ~31 sats, non-uniform slots -> ASSUMPTION).
    cfg.gps = mk('GPS',6,4,20180,55,1,360,[]);
    % NavIC/IRNSS: 3 GEO (32.5E, 83E, 131.5E) + 4 IGSO @29 deg: figure-8 ground tracks crossing the equator at 55E and 111.75E, 2 sats each 90 deg apart (tracks staggered 90)
    % on the track. Epoch GMST=0: equator-crossing longitude = RAAN + arg_lat, so the second sat of a track is (RAAN+180, u=180).
    cfg.navic = [ mkc('NavIC-GEO',35786,0,[0 32.5; 0 83; 0 131.5]); ...
                  mkc('NavIC-IGSO',35786,29,[55 0; 325 90; 21.75 90; 291.75 180]) ];
    cfg.galileo = mk('GAL',3,8,23222,56,1,360,[]);            % 24/3/1 Walker, 56 deg (nominal 24 of the planned 30)
    cfg.glonass = mk('GLO',3,8,19130,64.8,1,360,[]);          % 24/3/1 Walker, 64.8 deg
    % BeiDou-3: 24 MEO (24/3/1, 55 deg, 21528 km) + 3 GEO (80E, 110.5E, 140E) + 3 IGSO (55 deg) on ONE ground track crossing the equator at 118E
    cfg.beidou = [ mk('BDS-MEO',3,8,21528,55,1,360,[]); mkc('BDS-GEO',35786,0,[0 80; 0 110.5; 0 140]); mkc('BDS-IGSO',35786,55,[118 0; 358 120; 238 240]) ];
    % QZSS (4): 3 QZO (e=0.075, 41 deg, perigee 270 deg, ground-track centre 135E, one shared track) + 1 GEO (127E); planned 7 / considered 11 are ILLUSTRATIVE layouts.
    cfg.qzss    = [ mkc('QZSS-GEO',35786,0,[0 127]); mkc('QZSS-QZO',35786,41,qzo(3,135,0)) ];
    cfg.qzss_7  = [ mkc('QZSS-GEO',35786,0,[0 127; 0 90.5; 0 185]); mkc('QZSS-QZO',35786,41,qzo(4,135,0)) ];
    cfg.qzss_11 = [ cfg.qzss_7; mkc('QZSS-QZO-90E',35786,41,qzo(2,90,45)); mkc('QZSS-QZO-190E',35786,41,qzo(2,190,45)) ];
    cfg.iridium = mk('IRIDIUM',6,11,780,86.4,2,180,[]);       % Iridium NEXT 66/6/2 Walker star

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
    s = struct('name',name,'P',P,'S',S,'h',h,'inc',inc,'F',F,'span',span,'ltan',{ltan},'raan_off',0,'phase_off',0,'custom',[],'keep',[]);
end

function s = mkc(name,h,inc,custom)
    s = mk(name,size(custom,1),1,h,inc,1,360,[]); s.custom = custom;
end

function C = qzo(n,centre,phase0)
% n QZO satellites on ONE ground track (mean longitude = centre), equally spaced in time: RAAN = W0 - d, M = M0 + d, perigee 270 deg, e = 0.075.
    d = (360*(0:n-1)/n + phase0)'; C = [centre-270-d, 270+d, 0.075*ones(n,1), 270*ones(n,1), nan(n,2)];
end
