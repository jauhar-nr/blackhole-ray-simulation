function [x_path, y_path, status, r_path, phi_path, u_path] = rk4_ray(b, M, x0, hphi, Nmax)
% RK4_RAY
% Simulates one photon trajectory around a Schwarzschild black hole
%
% Equation:
%   d2u/dphi2 + u = 3*M*u^2
%
% using the substitution:
%   u = 1/r
%
% Input:
%   b    = impact parameter / initial ray offset
%   M    = black hole mass (geometrized units, G=c=1)
%   x0   = initial ray position at x = -x0
%   hphi = step size for integration with respect to phi
%   Nmax = maximum number of iterations
%
% Output:
%   x_path, y_path = ray trajectory in Cartesian coordinates
%   status         = 'capture' or 'escape'
%   r_path         = ray radius
%   phi_path       = polar angle
%   u_path         = variable u = 1/r

  rs = 2*M;  % event horizon

  if abs(b) < 1e-12
    error('Impact parameter b must not be zero.');
  end

  % Initial ray position: (-x0, b), initial direction parallel to +x
  r0   = sqrt(x0^2 + b^2);
  phi0 = atan2(b, -x0);

  % Orbit variable
  u = 1 / r0;

  % Initial condition approximating a straight ray in flat spacetime:
  % u = sin(phi)/b  -->  du/dphi = cos(phi)/b
  v = cos(phi0) / b;

  % Phi integration direction
  if b > 0
    h = -abs(hphi);
  else
    h = abs(hphi);
  end

  % Preallocation
  x_path   = zeros(1, Nmax);
  y_path   = zeros(1, Nmax);
  r_path   = zeros(1, Nmax);
  phi_path = zeros(1, Nmax);
  u_path   = zeros(1, Nmax);

  status = 'unknown';
  nsave = 0;

  for k = 1:Nmax

    % If u <= 0, then r -> infinity
    if u <= 0
        status = 'escape';
        break;
    end

    r = 1 / u;
    x = r * cos(phi0);
    y = r * sin(phi0);

    nsave = nsave + 1;
    x_path(nsave)   = x;
    y_path(nsave)   = y;
    r_path(nsave)   = r;
    phi_path(nsave) = phi0;
    u_path(nsave)   = u;

    % If it enters the event horizon
    if r <= rs
        status = 'capture';
        break;
    end

    % If it has passed the black hole and moved far right again
    if x >= x0
        status = 'escape';
        break;
    end

    % First-order system:
    % u' = v
    % v' = 3*M*u^2 - u

    % RK4 step
    k1u = v;
    k1v = 3*M*u^2 - u;

    u2 = u + 0.5*h*k1u;
    v2 = v + 0.5*h*k1v;
    k2u = v2;
    k2v = 3*M*u2^2 - u2;

    u3 = u + 0.5*h*k2u;
    v3 = v + 0.5*h*k2v;
    k3u = v3;
    k3v = 3*M*u3^2 - u3;

    u4 = u + h*k3u;
    v4 = v + h*k3v;
    k4u = v4;
    k4v = 3*M*u4^2 - u4;

    u = u + (h/6) * (k1u + 2*k2u + 2*k3u + k4u);
    v = v + (h/6) * (k1v + 2*k2v + 2*k3v + k4v);
    phi0 = phi0 + h;
  end

  % Trim arrays to the number of saved data points
  x_path   = x_path(1:nsave);
  y_path   = y_path(1:nsave);
  r_path   = r_path(1:nsave);
  phi_path = phi_path(1:nsave);
  u_path   = u_path(1:nsave);

  if strcmp(status, 'unknown')
    if nsave > 0 && r_path(end) <= rs
      status = 'capture';
    else
      status = 'escape';
    end
  end
end
