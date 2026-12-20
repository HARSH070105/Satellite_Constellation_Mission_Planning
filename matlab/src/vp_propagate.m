function [pos, vel] = vp_propagate(el, t, c)
% VP_PROPAGATE  ECEF position [N x 3 x Nt] km and rotating-frame velocity km/s. Epoch GMST = 0.
    t = reshape(t,1,[]);
    O = el.raan0 + el.raan_dot*t; u = el.u0 + el.u_dot*t;
    if isfield(el,'ecc') && any(el.ecc>0)       % Keplerian ellipse with J2-secular drift of Omega, omega, M
        e = el.ecc; w = el.argp0 + el.argp_dot*t; M = u - w; E = M + e.*sin(M);
        for it = 1:12, E = E - (E - e.*sin(E) - M)./(1 - e.*cos(E)); end
        nu = 2*atan2(sqrt(1+e).*sin(E/2), sqrt(1-e).*cos(E/2)); r = el.a.*(1 - e.*cos(E)); sp = sqrt(c.mu./(el.a.*(1-e.^2)));
        vr = sp.*e.*sin(nu); vt = sp.*(1 + e.*cos(nu)); u = w + nu;
    else, r = el.a; vr = 0; vt = el.a.*el.u_dot; end
    co=cos(O); so=sin(O); cu=cos(u); su=sin(u); ci=cos(el.inc); si=sin(el.inc);
    rx = co.*cu - so.*su.*ci; ry = so.*cu + co.*su.*ci; rz = su.*si; tx = -co.*su - so.*cu.*ci; ty = -so.*su + co.*cu.*ci; tz = cu.*si;
    x = r.*rx; y = r.*ry; z = r.*rz; vx = vr.*rx + vt.*tx; vy = vr.*ry + vt.*ty; vz = vr.*rz + vt.*tz;
    g = c.we*t; cg=cos(g); sg=sin(g);
    xe = x.*cg + y.*sg; ye = -x.*sg + y.*cg;
    vxe = vx.*cg + vy.*sg + c.we*ye; vye = -vx.*sg + vy.*cg - c.we*xe;
    Nt = numel(t); N = numel(el.a);
    pos = zeros(N,3,Nt); vel = zeros(N,3,Nt);
    pos(:,1,:)=reshape(xe,N,1,Nt); pos(:,2,:)=reshape(ye,N,1,Nt); pos(:,3,:)=reshape(z,N,1,Nt);
    vel(:,1,:)=reshape(vxe,N,1,Nt); vel(:,2,:)=reshape(vye,N,1,Nt); vel(:,3,:)=reshape(vz,N,1,Nt);
end
