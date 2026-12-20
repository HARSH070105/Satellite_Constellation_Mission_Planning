function T = run_config(varargin)
% RUN_CONFIG  Evaluate any constellation JSON file(s) (format: web/constellations/README.md) and print / save coverage metrics.
%   run_config('web/constellations/gps_24.json')            one file
%   run_config('a.json','b.json')  |  run_config('folder')  several files / every *.json in a folder (files starting with '_' skipped)
%   run_config(..., 'masks',[10 15], 'quick',true)           options: elevation masks (deg), coarser grid + 6 min step
%   Zones: core 20S-55N, ext 70S-70N, global, india.  Availability = N>=4 & PDOP<=6, 24 h.
%   run_config('builtin:gps')   a built-in: gps, navic, galileo, glonass, beidou, trishell_p1..p3 (staged TRISHELL), qzss, qzss_7, qzss_11, iridium, <system>_current (gps glonass galileo beidou navic qzss: real in-orbit TLE snapshot), proposed, xona, vyomic_244
%   run_config('builtin:gps+galileo+beidou')  or  run_config('builtin:gps','a.json','combine',true)   evaluate several together as ONE constellation
%                (ideal receiver using all satellites, one mask; inter-system clock biases ignored)
%   Returns a table; also writes docs/results/config_<name>.csv for each file.
    masks = [10 15]; quick = false; combine = false; files = {}; k = 1;
    while k <= numel(varargin)
        if ischar(varargin{k}) && strcmpi(varargin{k},'masks'), masks = varargin{k+1}; k = k+2;
        elseif ischar(varargin{k}) && strcmpi(varargin{k},'quick'), quick = varargin{k+1}; k = k+2;
        elseif ischar(varargin{k}) && strcmpi(varargin{k},'combine'), combine = varargin{k+1}; k = k+2;
        else, files{end+1} = varargin{k}; k = k+1; end %#ok<AGROW>
    end
    here = fileparts(mfilename('fullpath')); addpath(genpath(fullfile(here,'src')));
    list = {}; for i = 1:numel(files)
        if ~startsWith(files{i},'builtin:') && isfolder(files{i}), d = dir(fullfile(files{i},'*.json')); d = d(~startsWith({d.name},'_') & ~strcmp({d.name},'index.json')); list = [list, fullfile({d.folder},{d.name})]; %#ok<AGROW>
        else, list{end+1} = files{i}; end %#ok<AGROW>
    end
    if isempty(list), error('run_config:usage','give at least one constellation .json file or folder'); end
    cfg = vp_config(); c = cfg.const; if quick, g = vp_grid(8,36); t = 0:360:86400-360; else, g = vp_grid(6,48); t = 0:cfg.sim.dt:cfg.sim.dur-cfg.sim.dt; end
    w = vp_weights(g); rows = {}; outdir = fullfile(here,'..','docs','results'); if ~exist(outdir,'dir'), mkdir(outdir); end
    if combine, list = {['builtin:' strjoin(cellfun(@(x) regexprep(x,'^builtin:',''),list,'UniformOutput',false),'+')]}; end
    for f = 1:numel(list)
        [sh,name,stem] = resolve_spec(list{f},cfg);
        el = vp_build(sh,c);
        fprintf('\n== %s: %d satellites, %d shell(s) ==\n mask  zone    Nvis mean  min    %%>=4  PDOP95  avail%%  maxDop kHz\n',name,numel(el.a),numel(sh)); R = {};
        for mk = masks
            r = vp_eval(el,g.lat,g.lon,t,mk,c); r.avail = double(r.nvis>=4 & r.pdop<=cfg.sim.pdop_max);
            for z = {'core','ext','global','india'}
                m = vp_zone(g,z{1}); s = vp_stats(r.nvis,w,m,'nvis'); pp = vp_stats(r.pdop,w,m); a = vp_stats(r.avail,w,m); d = vp_stats(r.maxdop,w,m);
                fprintf('%5g  %-6s %9.2f %4d %8.2f %7.2f %7.1f %10.1f\n',mk,z{1},s.mean,s.min,s.pct_ge4,pp.p95,100*a.mean,d.max/1e3);
                R(end+1,:) = {name,mk,z{1},s.mean,s.min,s.pct_ge4,pp.p95,100*a.mean,d.max/1e3}; %#ok<AGROW>
            end
        end
        Tf = cell2table(R,'VariableNames',{'constellation','mask_deg','zone','nvis_mean','nvis_min','pct_time_ge4','pdop_p95','availability_pct','max_doppler_kHz'});
        writetable(Tf,fullfile(outdir,['config_' stem '.csv'])); rows = [rows; R]; %#ok<AGROW>
    end
    T = cell2table(rows,'VariableNames',{'constellation','mask_deg','zone','nvis_mean','nvis_min','pct_time_ge4','pdop_p95','availability_pct','max_doppler_kHz'});
    if nargout == 0, clear T; end
end

function [sh,name,stem] = resolve_spec(spec,cfg)
% 'builtin:a+b+c' (cfg fields; each part may also be a .json path) or a plain .json path -> shell struct array
    if startsWith(spec,'builtin:'), spec = spec(9:end); else, spec = ['@' spec]; end
    name = strrep(spec,'@',''); stem = regexprep(name,'[^\w+.-]','_'); [~,stem1] = fileparts(name); if ~contains(name,'+'), stem = stem1; end
    sh = []; seen = {}; sysmap = struct('proposed','trishell','trishell_p1','trishell','trishell_p2','trishell','trishell_p3','trishell','gps_current','gps','galileo_current','galileo', ...
        'glonass_current','glonass','beidou_current','beidou','navic_current','navic','qzss_current','qzss','qzss_7','qzss','qzss_11','qzss');
    for part = strsplit(strrep(spec,'@',''),'+')
        q = part{1}; sid = q; if isfield(sysmap,q), sid = sysmap.(q); end
        if any(strcmp(seen,sid)), error('run_config:overlap','''%s'' overlaps another selected variant of the same system (%s): same satellites would be counted twice; pick one',q,sid); end
        seen{end+1} = sid; %#ok<AGROW>
        if endsWith(q,'.json'), s = vp_load_config(q);
        elseif endsWith(q,'_current'), s = vp_load_config(fullfile(fileparts(mfilename('fullpath')),'..','data','current',[q(1:end-8) '.json']));
        elseif strcmp(q,'vyomic_244'), s = cfg.vyomic_244(38,65);
        elseif isfield(cfg,q) && isstruct(cfg.(q)), s = cfg.(q);
        else, error('run_config:unknown','unknown constellation ''%s'' (built-ins: gps navic galileo glonass beidou qzss iridium proposed xona vyomic_244 old200; or a .json file)',q); end
        sh = [sh; s(:)]; %#ok<AGROW>
    end
end
