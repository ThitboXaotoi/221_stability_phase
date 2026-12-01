% Phase portraits for x'' + b x' - k x + x^3 = 0, written as x' = v, v' = k x - b v - x^3.
% Draws from the results saved by stability_compute.m (no fixed points, eigenvalues, or
% stability are recomputed here), split into two figures:
%   Figure 1: every fixed point is decided by its eigenvalues (linearization).
%   Figure 2: some fixed point is not; its marker and title come from the simulation test.
% Style follows the Lecture 19 figures: gray streamlines with arrows, blue trajectories
% (ode45, RelTol 1e-7, AbsTol 1e-9), dashed eigendirections, filled (stable) / open
% (unstable) fixed points.
%
% Run (from the repository root, after stability_compute.m):
%   QT_QPA_PLATFORM=offscreen octave --no-gui --quiet src/stability_plot.m
% Output (in output/): fig_linearization.png, fig_simulation.png

1;  % script file, not a function file

% inputs and figures live in output/ next to src/, wherever the script is run from
SRC_DIR = fileparts(mfilename('fullpath'));
if isempty(SRC_DIR), SRC_DIR = pwd; end
OUT_DIR = fullfile(SRC_DIR, '..', 'output');

load(fullfile(OUT_DIR, 'stability_analysis.mat'));   % R (results per (b, k)), C (method parameters, window)

% ---- drawing parameters ----
G.WIN  = C.WIN;            % plot window [-WIN, WIN]^2, the same window that was analyzed
G.TMAX = 40;               % integration time of the blue trajectories, each direction
% start points of the blue trajectories (each integrated forward and backward)
G.STARTS = G.WIN * [-0.95 0.5; 0.95 -0.5; -0.95 -0.5; 0.95 0.5; ...
                    -0.35 0.95; 0.35 -0.95; 0.35 0.95; -0.35 -0.95];
% extra start points for closed loops around a fixed point whose eigenvalues all have zero
% real part, placed along the x-direction at these distances from it:
G.LOOP_FRAC_ALONE = [0.15 0.3 0.45 0.6];   % fractions of WIN, if it is the only fixed point
G.LOOP_FRAC_NEAR  = [0.14 0.28];           % fractions of the distance to the nearest other one
G.EIG_LEN = 0.6;           % how far from the fixed point the eigenvector arrows sit
G.AH      = 0.08;          % arrowhead size (plot units)
% skip a blue curve if, away from the fixed points (> FP_RADIUS), more than NEAR_FRAC of
% its length runs within NEAR_DIST of a dashed eigenvector line and nearly parallel to it
G.NEAR_DIST = 0.12;  G.NEAR_FRAC = 0.3;  G.FP_RADIUS = 0.25;
G.ORIGIN_TOL = C.FP_MERGE;     % a fixed point closer than this to (0, 0) is "the origin"
G.BLUE   = [0.25 0.42 0.88];
G.GRAY   = [0.80 0.80 0.80];
% eigenvector colors, by fixed point
G.ORANGE = [1.00 0.50 0.05];   % origin: slow (node) / unstable (saddle) direction
G.PURPLE = [0.58 0.45 0.86];   % origin: fast (node) / stable (saddle) direction
G.GREEN  = [0.15 0.60 0.25];   % other fixed points: slow direction
G.RED    = [0.85 0.15 0.15];   % other fixed points: fast direction
% layout in pixels
G.PANEL = 275;  G.GAP_X = 69;  G.GAP_Y = 101;  G.LEGEND = 132;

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

function Z = orbit(p, b, k, tmax, opts, dirs)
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

function tf = hugs_eigenvector(Z, EL, FP, d, frac, r)
  % true if, away from the fixed points (distance > r), more than frac of the curve's
  % length runs alongside a dashed eigenvector line: within distance d of it AND nearly
  % parallel to it (crossing a line does not count). EL rows: [px, py, vx, vy].
  tf = false;
  if isempty(EL) || rows(Z) < 2, return; end
  D = [diff(Z); 0 0];
  len = sqrt(sum(D.^2, 2));
  T = D ./ max(len, eps);
  far = true(rows(Z), 1);
  for q = 1:rows(FP)
    far = far & (hypot(Z(:,1) - FP(q,1), Z(:,2) - FP(q,2)) > r);
  end
  if sum(len(far)) == 0, tf = true; return; end
  along = false(rows(Z), 1);
  for e = 1:rows(EL)
    dist = abs((Z(:,1) - EL(e,1)) * EL(e,4) - (Z(:,2) - EL(e,2)) * EL(e,3));
    para = abs(T * EL(e, 3:4)') > 0.97;          % within about 14 degrees of the line
    along = along | (dist < d & para);
  end
  tf = sum(len(far & along)) / sum(len(far)) > frac;
end

function s = panel_title(labels)
  % 'origin label + others' label' (pluralized when the others agree)
  s = labels{1};
  if numel(labels) > 1
    rest = labels(2:end);
    if all(strcmp(rest, rest{1}))
      r = rest{1};
      if ~isempty(regexp(r, '(saddle|node|spiral|center)$', 'once')), r = [r 's']; end
      s = [s ' + ' r];
    else
      s = strjoin(labels, ' + ');
    end
  end
end

function used = draw_panel(P, G, ax)
  % one phase portrait; returns which legend items appear: [stable, unstable, orange,
  % purple, green, red]
  axes(ax);  hold on;
  b = P.b;  k = P.k;  FP = P.FP;  nF = rows(FP);  AH = G.AH;  W = G.WIN;
  used = false(1, 6);
  opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'MaxStep', 0.03, ...
                'Events', @(t, y) leave_box(t, y, W));

  % ---- background: gray streamlines with small gray arrows ----
  [X, Y] = meshgrid(linspace(-W, W, 41));
  [SX, SY] = meshgrid(linspace(-W*0.85, W*0.85, 6));
  U = Y;  V = k*X - b*Y - X.^3;
  hs = [streamline(X, Y, U, V, SX(:), SY(:)); streamline(X, Y, -U, -V, SX(:), SY(:))];
  set(hs, 'color', G.GRAY, 'linewidth', 0.5);
  for h = hs(:)'
    Z = [get(h, 'xdata')(:), get(h, 'ydata')(:)];
    Z = Z(all(isfinite(Z), 2), :);
    arrow_on(Z, 0.5, b, k, [0.70 0.70 0.70], 0.5*AH);
  end

  % ---- saved eigendirections, and the distance between fixed points ----
  EL = zeros(0, 4);
  for q = 1:nF
    for m = 1:rows(P.F{q}.dir_v)
      EL(end+1, :) = [FP(q,:), P.F{q}.dir_v(m,:)];
    end
  end
  dmin = inf;
  for q = 1:nF
    for q2 = q+1:nF
      dmin = min(dmin, norm(FP(q,:) - FP(q2,:)));
    end
  end

  % ---- start points: the fixed grid, plus loops around fixed points with Re(lambda) = 0 ----
  S = G.STARTS;
  for q = 1:nF
    if all(real(P.F{q}.lam) == 0)
      if nF > 1
        others = FP([1:q-1, q+1:nF], :);
        off = G.LOOP_FRAC_NEAR(:) * min(hypot(others(:,1) - FP(q,1), others(:,2) - FP(q,2)));
      else
        off = G.LOOP_FRAC_ALONE(:) * W;
      end
      sx = 1;  if FP(q,1) < -G.ORIGIN_TOL, sx = -1; end   % loop on the outer side
      S = [S; FP(q,1) + sx*off, FP(q,2) + 0*off];
    end
  end

  % ---- blue trajectories (skip ones that run along an eigenvector line) ----
  for p = 1:rows(S)
    Z = orbit(S(p, :), b, k, G.TMAX, opts, [1 -1]);
    if hugs_eigenvector(Z, EL, FP, G.NEAR_DIST, G.NEAR_FRAC, G.FP_RADIUS), continue; end
    plot(Z(:,1), Z(:,2), 'color', G.BLUE, 'linewidth', 1.3);
    arrow_on(Z, 0.3, b, k, G.BLUE, AH);
    arrow_on(Z, 0.7, b, k, G.BLUE, AH);
    plot(S(p,1), S(p,2), 'o', 'markersize', 3.5, ...
         'markerfacecolor', G.BLUE, 'markeredgecolor', [0.1 0.15 0.4]);
  end

  % ---- separatrices of saddles: leave along unstable, arrive along stable ----
  for q = 1:nF
    F = P.F{q};
    if ~(F.isreal && prod(real(F.lam)) < 0), continue; end
    vu = F.dir_v(1, :);  vs = F.dir_v(2, :);
    for sgn = [-1 1]
      Z = orbit(FP(q,:) + sgn * 0.01 * vu, b, k, G.TMAX, opts, 1);
      if ~hugs_eigenvector(Z, EL, FP, G.NEAR_DIST, G.NEAR_FRAC, G.FP_RADIUS)
        plot(Z(:,1), Z(:,2), 'color', G.BLUE, 'linewidth', 1.3);
        arrow_on(Z, 0.6, b, k, G.BLUE, AH);
      end
      Z = orbit(FP(q,:) + sgn * 0.01 * vs, b, k, G.TMAX, opts, -1);
      if ~hugs_eigenvector(Z, EL, FP, G.NEAR_DIST, G.NEAR_FRAC, G.FP_RADIUS)
        plot(Z(:,1), Z(:,2), 'color', G.BLUE, 'linewidth', 1.3);
        arrow_on(Z, 0.4, b, k, G.BLUE, AH);
      end
    end
  end

  % ---- dashed eigendirections across the whole window (drawn on top) ----
  % arrows near the fixed point: away from it if lambda > 0, toward it if lambda < 0
  L = min(G.EIG_LEN, 0.68 * dmin);                 % keep neighbors' arrows apart
  for q = 1:nF
    F = P.F{q};
    if norm(FP(q,:)) < G.ORIGIN_TOL
      cols = {G.ORANGE, G.PURPLE};  slot = [3 4];
    else
      cols = {G.GREEN, G.RED};      slot = [5 6];
    end
    for m = 1:numel(F.dir_lam)
      v = F.dir_v(m, :);
      E = FP(q,:) + 3*W * [-v; v];                 % longer than the window; axes clip it
      plot(E(:,1), E(:,2), '--', 'color', cols{m}, 'linewidth', 1.6);
      used(slot(m)) = true;
      if F.dir_lam(m) ~= 0
        for sgn = [-1 1]
          arrow(FP(q,:) + sgn * 0.65 * L * v, sign(F.dir_lam(m)) * sgn * v, cols{m}, 0.8*AH);
        end
      end
    end
  end

  % ---- fixed point markers: filled = stable, open = unstable (simulation where undecided) ----
  for q = 1:nF
    if any(strcmp(P.status.simulate{q}, {'asym', 'stable'}))
      face = 'k';  used(1) = true;
    else
      face = 'w';  used(2) = true;
    end
    plot(FP(q,1), FP(q,2), 'o', 'markersize', 7.5, 'markerfacecolor', face, ...
         'markeredgecolor', 'k', 'linewidth', 1.3);
  end

  axis([-W W -W W]);  box on;
  set(gca, 'fontsize', 9, 'layer', 'top');
  title({sprintf('b = %g,  k = %g', b, k), panel_title(P.label.simulate)}, 'fontsize', 10);
  xlabel('x');  ylabel('v = x''');
  hold off;
end

function make_figure(rowlist, G, fname)
  % rowlist: cell array of rows, each a cell array of panel results; a row with fewer
  % panels than the widest row is centered
  nr = numel(rowlist);
  nc = max(cellfun(@numel, rowlist));
  FW = nc*G.PANEL + (nc + 1)*G.GAP_X;
  FH = G.LEGEND + nr*G.PANEL + (nr + 0.6)*G.GAP_Y;
  fig = figure('visible', 'off', 'position', [0 0 FW FH]);
  used = false(1, 6);
  for i = 1:nr
    m = numel(rowlist{i});
    x0 = (FW - (m*G.PANEL + (m - 1)*G.GAP_X)) / 2;     % center the row
    for j = 1:m
      pos = [x0 + (j-1)*(G.PANEL + G.GAP_X), ...
             G.LEGEND + (nr - i)*(G.PANEL + G.GAP_Y) + 0.3*G.GAP_Y, G.PANEL, G.PANEL];
      ax = axes('position', pos ./ [FW FH FW FH]);
      used = used | draw_panel(rowlist{i}{j}, G, ax);
    end
  end

  % ---- legend with only the items that appear ----
  ax = axes('position', [0.02, 0.005, 0.96, (G.LEGEND - 10) / FH]);
  hold on;
  h = [plot(nan, nan, '-', 'color', G.GRAY, 'linewidth', 1), ...
       plot(nan, nan, '-', 'color', G.BLUE, 'linewidth', 1.5), ...
       plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'k', 'markeredgecolor', 'k'), ...
       plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'w', 'markeredgecolor', 'k'), ...
       plot(nan, nan, '--', 'color', G.ORANGE, 'linewidth', 2), ...
       plot(nan, nan, '--', 'color', G.PURPLE, 'linewidth', 2), ...
       plot(nan, nan, '--', 'color', G.GREEN, 'linewidth', 2), ...
       plot(nan, nan, '--', 'color', G.RED, 'linewidth', 2)];
  names = {'vector field', 'trajectories', 'stable fixed point', 'unstable fixed point', ...
           'origin: slow (node) / unstable (saddle) eigenvector', ...
           'origin: fast (node) / stable (saddle) eigenvector', ...
           'other fixed points: slow eigenvector', 'other fixed points: fast eigenvector'};
  keep = [true, true, used];
  axis(ax, 'off');
  lg = legend(h(keep), names(keep), 'location', 'north', 'fontsize', 9);
  set(lg, 'numcolumns', 2);
  legend(ax, 'boxoff');

  print(fig, fname, '-dpng', '-r200');
  close(fig);
end

% ---- split the panels: decided by linearization or not ----
decided = false(size(R));
for i = 1:rows(R)
  for j = 1:columns(R)
    decided(i, j) = ~any(strcmp(R{i, j}.status.eig, 'undecided'));
  end
end

% Figure 1: one row per value of b (in order), holding its decided panels in order of k
fig1 = {};
for j = 1:columns(R)
  row = R(decided(:, j), j)';
  if ~isempty(row), fig1{end+1} = row; end
end

% Figure 2: undecided panels in rows of 2, ordered by b, then by decreasing k
[ii, jj] = find(~decided);
[~, o] = sortrows([jj, ii]);
und = arrayfun(@(t) R{ii(t), jj(t)}, o, 'UniformOutput', false)';
fig2 = {};
for t = 1:2:numel(und)
  fig2{end+1} = und(t:min(t + 1, numel(und)));
end

make_figure(fig1, G, fullfile(OUT_DIR, 'fig_linearization.png'));
make_figure(fig2, G, fullfile(OUT_DIR, 'fig_simulation.png'));
