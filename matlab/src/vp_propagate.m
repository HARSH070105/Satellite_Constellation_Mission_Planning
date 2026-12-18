function [pos, vel] = vp_propagate(el, t, c)
% VP_PROPAGATE  ECEF position [N x 3 x Nt] km and rotating-frame velocity km/s. Epoch GMST = 0.
    t = reshape(t,1,[]);
    O = el.raan0 + el.raan_dot*t; u = el.u0 + el.u_dot*t;
    co=cos(O); so=sin(O); cu=cos(u); su=sin(u); ci=cos(el.inc); si=sin(el.inc);
    x = el.a.*(co.*cu - so.*su.*ci); y = el.a.*(so.*cu + co.*su.*ci); z = el.a.*su.*si;
    vm = el.a.*el.u_dot;
    vx = vm.*(-co.*su - so.*cu.*ci); vy = vm.*(-so.*su + co.*cu.*ci); vz = vm.*cu.*si;
    g = c.we*t; cg=cos(g); sg=sin(g);
    xe = x.*cg + y.*sg; ye = -x.*sg + y.*cg;
    vxe = vx.*cg + vy.*sg + c.we*ye; vye = -vx.*sg + vy.*cg - c.we*xe;
    Nt = numel(t); N = numel(el.a);
    pos = zeros(N,3,Nt); vel = zeros(N,3,Nt);
    pos(:,1,:)=reshape(xe,N,1,Nt); pos(:,2,:)=reshape(ye,N,1,Nt); pos(:,3,:)=reshape(z,N,1,Nt);
    vel(:,1,:)=reshape(vxe,N,1,Nt); vel(:,2,:)=reshape(vye,N,1,Nt); vel(:,3,:)=reshape(vz,N,1,Nt);
end
