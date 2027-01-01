function G = computeGravityJacobian(rECI)
%==========================================================================
% computeGravityJacobian - Analytic Jacobian of central+J2 gravity.
%
% This is the exact derivative of gravityJ2Acceleration.m. The previous
% complex-step implementation was excellent for verification but required
% three extra gravity evaluations at every PV-EKF propagation step. Keeping
% the complex-step comparison in the test suite gives the same verification
% value while the runtime filter uses the closed-form Jacobian.
%==========================================================================

    r = double(rECI(:));
    if numel(r) ~= 3 || any(~isfinite(r)) || norm(r) <= 0
        error('GIDEON:GravityJacobian','rECI must be a finite non-zero 3-vector.');
    end

    c = gideonConstants();
    mu = c.muEarthM3S2;
    Re = c.rEarthM;
    J2 = c.J2;

    x=r(1); y=r(2); z=r(3);
    s=x*x+y*y+z*z;
    rnorm=sqrt(s);

    % Central term: mu * (3 rr'/r^5 - I/r^3).
    Gcentral = mu * (3*(r*r')/rnorm^5 - eye(3)/rnorm^3);

    % J2 acceleration may be written as
    %   aJ2 = k * [x*p; y*p; z*q] * s^(-7/2)
    % with p=4z^2-x^2-y^2, q=2z^2-3x^2-3y^2.
    k = 1.5 * J2 * mu * Re^2;
    p = 4*z*z - x*x - y*y;
    q = 2*z*z - 3*x*x - 3*y*y;
    u = [x*p; y*p; z*q];

    Du = [4*z*z-3*x*x-y*y,   -2*x*y,                  8*x*z; ...
          -2*x*y,             4*z*z-x*x-3*y*y,        8*y*z; ...
          -6*x*z,             -6*y*z,                  6*z*z-3*x*x-3*y*y];

    rv = [x;y;z];
    GJ2 = k * (Du*s - 7*(u*rv')) / s^(9/2);
    G = Gcentral + GJ2;
    G = (G+G')/2; % gravitational acceleration derives from a scalar potential
end
