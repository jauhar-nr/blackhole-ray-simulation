clear all; close all; clc;

% =========================
% Simulation parameters
% =========================
M    = 1.0;        % geometrized units
rs   = 2*M;        % Schwarzschild radius
rph  = 3*M;        % photon sphere

x0   = 20*M;       % ray mulai dari x = -x0
hphi = 1e-3;       % step RK4
Nmax = 80000;      % iterasi maksimum

% =========================
% Find the critical impact parameter
% =========================
fcrit = @(b) classify_ray(b, M, x0, hphi, Nmax);

% Initial bracketing guess:
% one value should capture, one should escape
b_left  = 2.0*M;
b_right = 8.0*M;

fprintf('Check bracket:\n');
fprintf('f(%f) = %f\n', b_left,  fcrit(b_left));
fprintf('f(%f) = %f\n', b_right, fcrit(b_right));

[b_crit, ycrit] = bisection_critical(fcrit, b_left, b_right, 1e-6, 80);

b_theory = 3*sqrt(3)*M;

fprintf('\n=== Impact Parameter Kritis ===\n');
fprintf('b_crit numerik = %.8f\n', b_crit);
fprintf('b_crit teori   = %.8f\n', b_theory);
fprintf('error relatif  = %.8e\n', abs(b_crit - b_theory)/b_theory);

% =========================
% Plotting
% =========================
graphics_toolkit("qt");
figure;
set(gcf, 'color', 'k');

hold on;
axis equal;
grid on;
box on;

set(gca, 'color', 'k');
set(gca, 'xcolor', 'w');
set(gca, 'ycolor', 'w');
set(gca, 'position', [0.05 0.08 0.90 0.84]);

% Event horizon
th = linspace(0, 2*pi, 400);
fill(rs*cos(th), rs*sin(th), [0 0 0], ...
    'edgecolor', 'w', 'linewidth', 2);

% Photon sphere
plot(rph*cos(th), rph*sin(th), '--', ...
    'color', [0.6 0.6 0.6], 'linewidth', 1.5);

% =========================
% Parallel rays (upper side)
% =========================
b_min = 0.2*rs;
b_max = 6.5*rs;
Nrays = 10;

b_values = linspace(b_min, b_max, Nrays);

for i = 1:length(b_values)
    b = b_values(i);
    [x_ray, y_ray, status] = rk4_ray(b, M, x0, hphi, Nmax);

    if strcmp(status, 'capture')
        plot(x_ray, y_ray, 'color', [0.80 0.65 0.45], 'linewidth', 1.2);
    else
        plot(x_ray, y_ray, 'color', [0.95 0.82 0.62], 'linewidth', 1.2);
    end
end

% =========================
% Parallel rays (lower side, symmetric)
% =========================
for i = 1:length(b_values)
    b = -b_values(i);
    [x_ray, y_ray, status] = rk4_ray(b, M, x0, hphi, Nmax);

    if strcmp(status, 'capture')
        plot(x_ray, y_ray, 'color', [0.80 0.65 0.45], 'linewidth', 1.2);
    else
        plot(x_ray, y_ray, 'color', [0.95 0.82 0.62], 'linewidth', 1.2);
    end
end

% =========================
% Upper and lower critical rays
% =========================
[xc1, yc1, status1] = rk4_ray( b_crit, M, x0, hphi, Nmax);
[xc2, yc2, status2] = rk4_ray(-b_crit, M, x0, hphi, Nmax);

plot(xc1, yc1, 'w', 'linewidth', 2.2);
plot(xc2, yc2, 'w', 'linewidth', 2.2);

% b_crit marker
x_mark = 15*M;
plot([x_mark x_mark], [0 b_crit], 'w', 'linewidth', 2.5);
text(x_mark + 0.5, 0.5*b_crit, sprintf('b_c = %.3f', b_crit), ...
    'color', 'w', 'fontsize', 12);

xlabel('x');
ylabel('y');
title('Parallel Light Rays around a Schwarzschild Black Hole', 'color', 'w');

xlim([-x0, x0]);
ylim([-1.2*b_max, 1.2*b_max]);
