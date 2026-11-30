% Phase portraits for x'' + b x' - k x + x^3 = 0, as x' = v, v' = k x - b v - x^3.
% 3 x 3 grid laid out like the stability diagram: b across, k down.
% Style follows the Lecture 19 figures: gray streamlines with arrows, blue
% trajectories, dashed eigendirections, filled (stable) / open (unstable) fixed points.
% Run (from this directory): QT_QPA_PLATFORM=offscreen octave --no-gui --quiet stability_phase.m
% Output: stability_phase.png (same directory)

1;  % script file, not a function file

% ---- parameters (edit here) ----
% |b| = 2.5 with |k| = 0.5 gives nodes (b^2 > 8k and b^2 > -4k), so real eigenvectors.
% Smaller |b| gives spirals, which have no real eigenvectors to draw.
BS   = [-2.5, 0, 2.5];   % columns, left to right
KS   = [0.5, 0, -0.5];   % rows, top to bottom
WIN  = 1.5;              % plot window [-WIN, WIN]^2 in (x, v)
TMAX = 40;               % integration time, each direction
% start points of the blue trajectories (each integrated forward and backward)
STARTS = WIN * [-0.95 0.5; 0.95 -0.5; -0.95 -0.5; 0.95 0.5; -0.35 0.95; 0.35 -0.95; 0.35 0.95; -0.35 -0.95];
% extra start points for b = 0, k <= 0, to show the closed orbits around the origin
CENTER_STARTS = WIN * [0.15 0; 0.3 0; 0.45 0; 0.6 0];
EIG_LEN = 0.6;           % sets how far from the fixed point the eigenvector arrows sit
AH      = 0.08;          % arrowhead size (plot units)
BLUE    = [0.25 0.42 0.88];
GRAY    = [0.80 0.80 0.80];
% eigenvector colors, by fixed point
ORANGE  = [1.00 0.50 0.05];   % origin: slow (node) / unstable (saddle) direction
PURPLE  = [0.58 0.45 0.86];   % origin: fast (node) / stable (saddle) direction
GREEN   = [0.15 0.60 0.25];   % outer pair (+-sqrt(k), 0): slow direction
RED     = [0.85 0.15 0.15];   % outer pair (+-sqrt(k), 0): fast direction
FIG_W   = 1100;  FIG_H = 1320;   % figure size (pixels)

function d = field(~, y, b, k)
  d = [y(2); k*y(1) - b*y(2) - y(1)^3];
end

function [value, isterminal, direction] = leave_box(~, y, win)
  value = 1.02*win - max(abs(y));
  isterminal = 1;
  direction = -1;
end

function arrow(p, d, c, h)
  % filled arrowhead at point p pointing along d, size h in plot units
  if norm(d) < 1e-12, return; end
  d = d(:)' / norm(d);  n = [-d(2), d(1)];  p = p(:)';
  tri = [p + h*d; p - 0.6*h*d + 0.45*h*n; p - 0.6*h*d - 0.45*h*n];
  fill(tri(:,1), tri(:,2), c, 'edgecolor', c);
end

function Z = orbit(p, b, k, win, tmax, opts, dirs)
  % trajectory through p; dirs = [1 -1] for forward and backward
  Z = p(:)';
  for s = dirs
    [~, W] = ode45(@(t, y) field(t, y, b, k), [0 s*tmax], p(:), opts);
    if s > 0, Z = [Z(1:end-1, :); W]; else, Z = [flipud(W); Z(2:end, :)]; end
  end
end

function arrow_on(Z, frac, b, k, c, h)
  % arrowhead at a fraction of the arc length, pointing along the vector field
  if rows(Z) < 3, return; end
  s = [0; cumsum(sqrt(sum(diff(Z).^2, 2)))];
  if s(end) < 0.3, return; end
  q = find(s >= frac*s(end), 1);
  arrow(Z(q,:), field(0, Z(q,:)', b, k), c, h);
end

function lam = eigs2(b, c)
  % eigenvalues of A = [0 1; c -b]: lambda^2 + b lambda - c = 0
  disc = b^2 + 4*c;
  if disc < 0
    lam = [];  % complex pair: no real eigenvectors
  else
    lam = [(-b + sqrt(disc))/2, (-b - sqrt(disc))/2];
  end
end

function s = classify(b, k)
  if k > 0
    if b > 0, w = 'stable'; elseif b < 0, w = 'unstable'; else, w = ''; end
    if b == 0
      kind = 'centers';
    elseif b^2 < 8*k
      kind = [w ' spirals'];
    else
      kind = [w ' nodes'];
    end
    s = ['saddle + ', kind];
  elseif k == 0
    if b > 0, s = 'asymptotically stable';
    elseif b == 0, s = 'stable, not asympt. stable';
    else, s = 'unstable'; end
  else
    if b > 0, w = 'stable'; elseif b < 0, w = 'unstable'; else, w = ''; end
    if b == 0, s = 'center';
    elseif b^2 < -4*k, s = [w ' spiral'];
    else, s = [w ' node']; end
  end
end

fig = figure('visible', 'off', 'position', [0 0 FIG_W FIG_H]);
[X, Y] = meshgrid(linspace(-WIN, WIN, 41));
[SX, SY] = meshgrid(linspace(-WIN*0.85, WIN*0.85, 6));
opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'MaxStep', 0.03, ...
              'Events', @(t, y) leave_box(t, y, WIN));
nr = numel(KS);  nc = numel(BS);

% manual layout (normalized figure units), legend strip at the bottom
LEG_H = 0.10;  PW = 0.25;  PH = PW * FIG_W / FIG_H;
GX = (1 - nc*PW) / (nc + 1);  GY = (1 - LEG_H - nr*PH) / (nr + 0.6);

for i = 1:nr
  for j = 1:nc
    b = BS(j);  k = KS(i);
    axes('position', [GX + (j-1)*(PW + GX), LEG_H + (nr - i)*(PH + GY) + 0.3*GY, PW, PH]);
    hold on;

    % ---- background: gray streamlines with small gray arrows ----
    U = Y;  V = k*X - b*Y - X.^3;
    hs = [streamline(X, Y, U, V, SX(:), SY(:)); streamline(X, Y, -U, -V, SX(:), SY(:))];
    set(hs, 'color', GRAY, 'linewidth', 0.5);
    for h = hs(:)'
      Z = [get(h, 'xdata')(:), get(h, 'ydata')(:)];
      Z = Z(all(isfinite(Z), 2), :);
      arrow_on(Z, 0.5, b, k, [0.70 0.70 0.70], 0.5*AH);
    end

    % ---- blue trajectories through the start points ----
    P = STARTS;
    if b == 0 && k <= 0, P = [P; CENTER_STARTS]; end
    for p = 1:rows(P)
      Z = orbit(P(p, :), b, k, WIN, TMAX, opts, [1 -1]);
      plot(Z(:,1), Z(:,2), 'color', BLUE, 'linewidth', 1.3);
      arrow_on(Z, 0.3, b, k, BLUE, AH);
      arrow_on(Z, 0.7, b, k, BLUE, AH);
      plot(P(p,1), P(p,2), 'o', 'markersize', 3.5, ...
           'markerfacecolor', BLUE, 'markeredgecolor', [0.1 0.15 0.4]);
    end

    % ---- saddle separatrices: leave along the unstable direction, arrive along the stable one ----
    if k > 0
      lam = eigs2(b, k);  lu = max(lam);  ls = min(lam);
      vu = [1, lu] / norm([1, lu]);  vs = [1, ls] / norm([1, ls]);
      for sgn = [-1 1]
        Z = orbit(sgn * 0.01 * vu, b, k, WIN, TMAX, opts, 1);
        plot(Z(:,1), Z(:,2), 'color', BLUE, 'linewidth', 1.3);
        arrow_on(Z, 0.6, b, k, BLUE, AH);
        Z = orbit(sgn * 0.01 * vs, b, k, WIN, TMAX, opts, -1);
        plot(Z(:,1), Z(:,2), 'color', BLUE, 'linewidth', 1.3);
        arrow_on(Z, 0.4, b, k, BLUE, AH);
      end
    end

    % ---- fixed points (a, 0) ----
    if k > 0, A = [0, sqrt(k), -sqrt(k)]; else, A = 0; end

    % ---- dashed eigendirections across the whole window (drawn on top) ----
    % arrows stay near the fixed point: away from it if lambda > 0, toward it if lambda < 0
    L = min(EIG_LEN, 0.68 * sqrt(max(k, 0)) + (k <= 0) * EIG_LEN);  % keep neighbors' arrows apart
    for a = A
      lam = eigs2(b, k - 3*a^2);
      if isempty(lam), continue; end
      if abs(lam(1) - lam(2)) < 1e-12, lam = lam(1); end   % repeated: one direction
      % order: first = slow/unstable, second = fast/stable
      if numel(lam) == 2
        if prod(lam) < 0
          lam = [max(lam), min(lam)];               % saddle: unstable, stable
        else
          [~, o] = sort(abs(lam));  lam = lam(o);   % node: slow, fast
        end
      end
      if a == 0, cols = {ORANGE, PURPLE}; else, cols = {GREEN, RED}; end
      for m = 1:numel(lam)
        v = [1, lam(m)];  v = v / norm(v);     % eigenvector of [0 1; c -b] is (1, lambda)
        E = [a, 0] + 3*WIN * [-v; v];          % longer than the window; the axes clip it
        plot(E(:,1), E(:,2), '--', 'color', cols{m}, 'linewidth', 1.6);
        if abs(lam(m)) > 1e-12
          for sgn = [-1 1]
            q = [a, 0] + sgn * 0.65 * L * v;
            arrow(q, sign(lam(m)) * sgn * v, cols{m}, 0.8*AH);
          end
        end
      end
    end

    % ---- fixed point markers: filled = stable, open = unstable ----
    for a = A
      if a == 0, stable = (k <= 0) && (b >= 0); else, stable = (b >= 0); end
      if stable, face = 'k'; else, face = 'w'; end
      plot(a, 0, 'o', 'markersize', 7.5, 'markerfacecolor', face, ...
           'markeredgecolor', 'k', 'linewidth', 1.3);
    end

    axis([-WIN WIN -WIN WIN]);  box on;
    set(gca, 'fontsize', 9, 'layer', 'top');
    title({sprintf('b = %g,  k = %g', b, k), classify(b, k)}, 'fontsize', 10);
    if i == nr, xlabel('x'); end
    if j == 1, ylabel('v = x'''); end
    hold off;
  end
end

% ---- shared legend in the bottom strip ----
ax = axes('position', [0.05 0.005 0.9 LEG_H - 0.01]);
hold on;
% first column: curves and fixed points; second column: eigenvectors by fixed point
h = zeros(1, 8);
h(1) = plot(nan, nan, '-', 'color', GRAY, 'linewidth', 1);
h(2) = plot(nan, nan, '-', 'color', BLUE, 'linewidth', 1.5);
h(3) = plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'k', 'markeredgecolor', 'k');
h(4) = plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'w', 'markeredgecolor', 'k');
h(5) = plot(nan, nan, '--', 'color', ORANGE, 'linewidth', 2);
h(6) = plot(nan, nan, '--', 'color', PURPLE, 'linewidth', 2);
h(7) = plot(nan, nan, '--', 'color', GREEN, 'linewidth', 2);
h(8) = plot(nan, nan, '--', 'color', RED, 'linewidth', 2);
axis(ax, 'off');
lg = legend(h, {'vector field', 'trajectories', ...
                'stable fixed point', 'unstable fixed point', ...
                'origin: slow eigenvector (node) / unstable direction (saddle)', ...
                'origin: fast eigenvector (node) / stable direction (saddle)', ...
                'outer pair (\pm\surd{k}, 0): slow eigenvector', ...
                'outer pair (\pm\surd{k}, 0): fast eigenvector'}, ...
            'location', 'north', 'fontsize', 9);
set(lg, 'numcolumns', 2);
legend(ax, 'boxoff');

print(fig, 'stability_phase.png', '-dpng', '-r200');
