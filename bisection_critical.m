function [c,yc] = bisection_critical(f,a,b,tol,Niter)
% BISECTION_CRITICAL
%
% f     = function handle
% a     = left initial guess
% b     = right initial guess
% tol   = tolerance
% Niter = maximum number of iterations

  ya = f(a);
  yb = f(b);

  if ya*yb > 0
    error('f(a) and f(b) must have opposite signs. Choose a valid interval.');
  end

  c = (a+b)/2;
  yc = f(c);

  % Bisection Method
  for k = 1:Niter

    c0 = c; % old c

    if yc == 0
      a = c;
      b = c;
    elseif ya*yc < 0
      b = c;
      yb = yc;
    else
      a = c;
      ya = yc;
    end

    c = (a+b)/2; % new c
    yc = f(c);

    if abs(c0) > eps
      err = abs((c-c0)/c0);
    else
      err = abs(c-c0);
    end

    if err < tol
      break;
    end

    % Uncomment to display iteration details
    % printf('Niter=%2.0f a=%8.6f b=%8.6f c=%8.6f yc=%8.6f\n', k, a, b, c, yc);

  end
end
