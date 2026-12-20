function [shells, name, note] = vp_load_config(file)
% VP_LOAD_CONFIG  Read a constellation JSON file (format: web/constellations/README.md) -> shell struct array for vp_build.
%   [shells,name,note] = vp_load_config('web/constellations/gps_24.json')
    J = jsondecode(fileread(file)); name = 'unnamed'; note = '';
    if isfield(J,'name'), name = J.name; end, if isfield(J,'note'), note = J.note; end
    if ~isfield(J,'shells') || isempty(J.shells), error('vp_load_config:bad','%s: config needs a non-empty ''shells'' list',file); end
    c = vp_config().const; shells = [];
    for i = 1:numel(J.shells)
        if iscell(J.shells), s = J.shells{i}; else, s = J.shells(i); end      % jsondecode gives a struct array or a cell array
        w = sprintf('%s: shell #%d (%s)',file,i,getd(s,'name','?'));
        h = num(s,'altitude_km',w,150,60000,[]);
        if isfield(s,'inclination_deg') && ischar(s.inclination_deg) && strcmp(s.inclination_deg,'sso')
            a = c.Re+h; if abs(c.sun_rate/(1.5*c.J2*(c.Re/a)^2*sqrt(c.mu/a^3))) > 1, error('vp_load_config:bad','%s: no sun-synchronous inclination exists at %g km',w,h); end
            inc = NaN;
        else, inc = num(s,'inclination_deg',w,0,180,[]); end
        nm = char(getd(s,'name',sprintf('shell%d',i)));
        if isfield(s,'satellites')
            q = s.satellites; if isempty(q), error('vp_load_config:bad','%s: ''satellites'' must be non-empty',w); end
            cus = nan(numel(q),6);
            for j = 1:numel(q)
                if iscell(q), x = q{j}; else, x = q(j); end
                ecc = getd(x,'eccentricity',0); argp = getd(x,'arg_perigee_deg',0);
                if isfield(x,'mean_anomaly_deg'), u = argp + x.mean_anomaly_deg;
                elseif isfield(x,'arg_lat_deg') && ecc == 0 && argp == 0, u = x.arg_lat_deg;
                else, error('vp_load_config:bad','%s: give ''arg_lat_deg'' (circular) or ''mean_anomaly_deg'' (+ ''arg_perigee_deg'', ''eccentricity'')',w); end
                cus(j,:) = [x.raan_deg u ecc argp getd(x,'altitude_km',NaN) getd(x,'inclination_deg',NaN)];
            end
            sh = struct('name',nm,'P',size(cus,1),'S',1,'h',h,'inc',inc,'F',1,'span',360,'ltan',[],'raan_off',0,'phase_off',0,'custom',cus,'keep',[]);
        else
            P = num(s,'planes',w,1,500,[]); S = num(s,'sats_per_plane',w,1,500,[]);
            if P ~= fix(P) || S ~= fix(S), error('vp_load_config:bad','%s: planes / sats_per_plane must be integers',w); end
            lt = []; if isfield(s,'ltan_hours'), lt = s.ltan_hours(:)'; if numel(lt) ~= P, error('vp_load_config:bad','%s: ''ltan_hours'' needs one entry per plane (%d)',w,P); end, end
            sh = struct('name',nm,'P',P,'S',S,'h',h,'inc',inc,'F',num(s,'phasing',w,-1e9,1e9,1),'span',num(s,'raan_span_deg',w,0,360,360),'ltan',lt, ...
                        'raan_off',num(s,'raan_offset_deg',w,-1e9,1e9,0),'phase_off',num(s,'phase_offset_deg',w,-1e9,1e9,0),'custom',[],'keep',[]);
            if isfield(s,'plane_indices')
                kp = s.plane_indices(:)'; if isempty(kp) || any(kp ~= fix(kp)) || any(kp < 0) || any(kp >= P), error('vp_load_config:bad','%s: ''plane_indices'' must be integers in [0, %d]',w,P-1); end
                sh.keep = unique(kp);
            end
        end
        if isempty(shells), shells = sh; else, shells(end+1,1) = sh; end %#ok<AGROW>
    end
end

function v = getd(s,f,d), if isfield(s,f), v = s.(f); else, v = d; end, end
function v = num(s,f,w,lo,hi,def)
    if isfield(s,f), v = s.(f); elseif ~isempty(def), v = def; else, error('vp_load_config:bad','%s: missing ''%s''',w,f); end
    if ~isnumeric(v) || ~isscalar(v), error('vp_load_config:bad','%s: ''%s'' must be a number',w,f); end
    if v < lo || v > hi, error('vp_load_config:bad','%s: ''%s''=%g outside [%g, %g]',w,f,v,lo,hi); end
end
