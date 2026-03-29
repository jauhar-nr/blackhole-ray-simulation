function s = classify_ray(b, M, x0, hphi, Nmax)
% CLASSIFY_RAY
% Classifies a single ray:
%   s = -1  --> capture
%   s = +1  --> escape

  [~, ~, status] = rk4_ray(b, M, x0, hphi, Nmax);

  if strcmp(status, 'capture')
    s = -1;
  else
    s = 1;
  end
end
