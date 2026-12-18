function inc = vp_sso_inc(h, c)
% Sun-synchronous inclination [deg] for circular orbit of altitude h [km].
    a = c.Re + h; n = sqrt(c.mu/a^3);
    inc = acosd(-c.sun_rate / (1.5*c.J2*(c.Re/a)^2*n));
end
