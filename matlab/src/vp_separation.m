function s = vp_separation(el, days, dt)
% VP_SEPARATION  Closest approach between every satellite pair over `days` (linear-interpolated closest approach per step).
%   Returns min separation overall / within shells / between shells, and counts of pairs closer than 10/25/50 km.
    if nargin < 2, days = 1; end, if nargin < 3, dt = 2; end
    c = vp_config().const; N = numel(el.a);
    [I,J] = find(triu(true(N),1)); dmin = inf(numel(I),1);
    ns = floor(days*86400/dt); chunk = 150;
    for k0 = 0:chunk:ns-1
        t = (k0:min(k0+chunk,ns))*dt; pos = vp_propagate(el,t,c);
        Rx = squeeze(pos(J,1,:)-pos(I,1,:)); Ry = squeeze(pos(J,2,:)-pos(I,2,:)); Rz = squeeze(pos(J,3,:)-pos(I,3,:));
        Ax=Rx(:,1:end-1); Ay=Ry(:,1:end-1); Az=Rz(:,1:end-1); Dx=Rx(:,2:end)-Ax; Dy=Ry(:,2:end)-Ay; Dz=Rz(:,2:end)-Az;
        tau = min(max(-(Ax.*Dx+Ay.*Dy+Az.*Dz)./(Dx.^2+Dy.^2+Dz.^2+1e-12),0),1);
        d = sqrt((Ax+tau.*Dx).^2+(Ay+tau.*Dy).^2+(Az+tau.*Dz).^2);
        dmin = min(dmin, min(d,[],2));
    end
    same = el.shell(I)==el.shell(J);
    s.min_all = min(dmin); s.min_intra = min(dmin(same)); s.min_inter = min([dmin(~same); inf]);
    s.n_lt10 = sum(dmin<10); s.n_lt25 = sum(dmin<25); s.n_lt50 = sum(dmin<50);
    sh = unique(el.shell); for q = sh', s.per_shell(q+1) = min(dmin(same & el.shell(I)==q)); end
end
