function [sat_ecef, sat_eci, vel_ecef, elements] = propagate_j2_constellation(T, P, F, h_km, inc_deg, t_vec, const)
% PROPAGATE_J2_CONSTELLATION Propagates a Walker Delta constellation with J2 secular effects.
%   [sat_ecef, sat_eci, vel_ecef, elements] = propagate_j2_constellation(T, P, F, h_km, inc_deg, t_vec, const)
%
%   Inputs:
%     T, P, F  - Walker Delta parameters (Total sats, Planes, Phasing factor)
%     h_km     - Circular altitude [km]
%     inc_deg  - Inclination [deg]
%     t_vec    - Time vector [1 x Nt] in seconds from epoch
%     const    - Struct with Re, mu, J2, we
%
%   Outputs:
%     sat_ecef - [T x 3 x Nt] satellite positions in ECEF [km]
%     sat_eci  - [T x 3 x Nt] satellite positions in ECI [km]
%     vel_ecef - [T x 3 x Nt] satellite inertial velocities expressed in ECEF [km/s]
%     elements - Struct with plane_id [T x 1], sat_in_plane [T x 1], raan0, u0,
%                raan_dot, u_dot, a_km, inc_rad

    Re = const.Re;
    mu = const.mu;
    J2 = const.J2;
    we = const.we;

    a = Re + h_km;
    inc = deg2rad(inc_deg);
    n0 = sqrt(mu / a^3);

    % First-order secular J2 rates (circular orbit e = 0, p = a)
    factor = 1.5 * J2 * (Re / a)^2 * n0;
    raan_dot = -factor * cos(inc);
    omega_dot = 0.5 * factor * (5 * cos(inc)^2 - 1);
    M_dot = n0 + 0.5 * factor * sqrt(1) * (3 * cos(inc)^2 - 1);
    u_dot = omega_dot + M_dot;

    S_per_P = T / P;
    if abs(S_per_P - round(S_per_P)) > 1e-9
        error('Total satellites T (%d) must be divisible by planes P (%d).', T, P);
    end
    S_per_P = round(S_per_P);

    plane_id     = zeros(T, 1);
    sat_in_plane = zeros(T, 1);
    raan0        = zeros(T, 1);
    u0           = zeros(T, 1);

    idx = 0;
    for p = 0:(P - 1)
        raan_p = 2 * pi * p / P;
        for s = 0:(S_per_P - 1)
            idx = idx + 1;
            plane_id(idx)     = p + 1;
            sat_in_plane(idx) = s + 1;
            raan0(idx)        = raan_p;
            u0(idx)           = mod(2 * pi * s / S_per_P + 2 * pi * F * p / T, 2 * pi);
        end
    end

    Nt = numel(t_vec);
    t_row = reshape(t_vec, 1, Nt);

    % [T x Nt] orbital angles
    raan_t = raan0 + raan_dot * t_row;
    u_t    = u0    + u_dot    * t_row;

    cos_O = cos(raan_t); sin_O = sin(raan_t);
    cos_u = cos(u_t);    sin_u = sin(u_t);
    cos_i = cos(inc);    sin_i = sin(inc);

    % ECI Position [T x Nt]
    x_eci = a * (cos_O .* cos_u - sin_O .* sin_u * cos_i);
    y_eci = a * (sin_O .* cos_u + cos_O .* sin_u * cos_i);
    z_eci = a * (sin_u * sin_i);

    % ECI Velocity (dominant circular tangential speed v = a * u_dot) [T x Nt]
    v_mag = a * u_dot;
    vx_eci = v_mag * (-cos_O .* sin_u - sin_O .* cos_u * cos_i);
    vy_eci = v_mag * (-sin_O .* sin_u + cos_O .* cos_u * cos_i);
    vz_eci = v_mag * (cos_u * sin_i);

    % Rotate ECI -> ECEF by Greenwich Sidereal Angle theta_g = we * t
    theta_g = we * t_row;
    cos_g = cos(theta_g);
    sin_g = sin(theta_g);

    x_ecef =  x_eci .* cos_g + y_eci .* sin_g;
    y_ecef = -x_eci .* sin_g + y_eci .* cos_g;
    z_ecef =  z_eci;

    % Range-rate velocity in ECEF (subtract Earth rotation cross-product for Doppler)
    vx_rot =  vx_eci .* cos_g + vy_eci .* sin_g + we * y_ecef;
    vy_rot = -vx_eci .* sin_g + vy_eci .* cos_g - we * x_ecef;
    vz_rot =  vz_eci;

    sat_eci  = permute(cat(3, x_eci,  y_eci,  z_eci),  [1 3 2]);
    sat_ecef = permute(cat(3, x_ecef, y_ecef, z_ecef), [1 3 2]);
    vel_ecef = permute(cat(3, vx_rot, vy_rot, vz_rot), [1 3 2]);

    elements.plane_id     = plane_id;
    elements.sat_in_plane = sat_in_plane;
    elements.raan0        = raan0;
    elements.u0           = u0;
    elements.raan_dot     = raan_dot;
    elements.u_dot        = u_dot;
    elements.a_km         = a;
    elements.inc_rad      = inc;
end
