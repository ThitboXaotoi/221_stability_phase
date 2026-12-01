% Phase portraits for x'' + b x' - k x + x^3 = 0, written as x' = v, v' = k x - b v - x^3.
% 3 x 3 grid laid out like the stability diagram: b across, k down.
%
% Everything drawn is computed numerically from the vector field (x', v'); no analytical
% results (fixed-point formulas, eigenvalue formulas, stability conditions) are used.
%
% Numerical method (each value is a named constant below):
%  1. Fixed points: fsolve on (x', v') = (0, 0), started from an FP_GRID x FP_GRID grid of
%     guesses covering the plot window. Solutions with residual below FP_RESID are kept;
%     solutions closer together than FP_MERGE are counted as one fixed point.
%  2. Linearization: Jacobian of the vector field by central finite differences, step JAC_H.
%  3. Eigenvalues: eig() of the Jacobian. A real or imaginary part smaller than ZERO_TOL in
%     magnitude is treated as 0 (a fixed point where the vector field vanishes to high
%     order, such as x^3, is only located to about 1e-5, which perturbs the eigenvalues).
%     Real eigenvectors: null vector of (J - lambda I), computed with svd().
%  4. Stability from the eigenvalues (Lecture 18, Theorems 1 and 2): all real parts < 0 ->
%     asymptotically stable; some real part > 0 -> unstable; otherwise undecided.
%  5. Undecided fixed points, two versions of the figure:
%     'simulate':  start at distance SIM_DELTA from the fixed point in SIM_DIRS directions
%                  and integrate to time SIM_T. Unstable if the distance ever exceeds
%                  SIM_EPS; asymptotically stable if, for every start, the largest distance
%                  over the last 10% of the time is below SIM_ASYM * SIM_DELTA; otherwise
%                  stable, not asymptotically stable. (A finite-time version of the
%                  epsilon-delta definitions of stability and asymptotic stability.)
%     'undecided': gray marker; no conclusion is drawn.
%  6. Trajectories: ode45 (Dormand-Prince Runge-Kutta), RelTol 1e-7, AbsTol 1e-9,
%     stopped when they leave the window.
% Software: GNU Octave (fsolve, eig, svd, ode45, streamline).
%
% Run (from this directory): QT_QPA_PLATFORM=offscreen octave --no-gui --quiet stability_phase.m
% Output: stability_phase_simulate.png, stability_phase_undecided.png, stability_results.txt

1;  % script file, not a function file

% fsolve warns when a starting guess sits where the Jacobian is singular (e.g. x = 0 with
% k = 0); such runs either still converge or are rejected by the residual check below.
warning('off', 'Octave:singular-matrix');
warning('off', 'Octave:nearly-singular-matrix');

% ---- figure parameters ----
C.BS   = [-2.5, 0, 2.5];   % columns, left to right
C.KS   = [0.5, 0, -0.5];   % rows, top to bottom
C.WIN  = 1.5;              % plot window [-WIN, WIN]^2 in (x, v)
C.TMAX = 40;               % integration time of the blue trajectories, each direction
% start points of the blue trajectories (each integrated forward and backward)
C.STARTS = C.WIN * [-0.95 0.5; 0.95 -0.5; -0.95 -0.5; 0.95 0.5; ...
                    -0.35 0.95; 0.35 -0.95; 0.35 0.95; -0.35 -0.95];
% extra start points for closed loops around a fixed point whose eigenvalues all have zero
% real part, placed along the x-direction at these distances from it:
C.LOOP_FRAC_ALONE = [0.15 0.3 0.45 0.6];   % fractions of WIN, if it is the only fixed point
C.LOOP_FRAC_NEAR  = [0.14 0.28];           % fractions of the distance to the nearest other one
C.EIG_LEN = 0.6;           % how far from the fixed point the eigenvector arrows sit
C.AH      = 0.08;          % arrowhead size (plot units)
% skip a blue curve if, away from the fixed points (> FP_RADIUS), more than NEAR_FRAC of
% its length runs within NEAR_DIST of a dashed eigenvector line and nearly parallel to it
C.NEAR_DIST = 0.12;  C.NEAR_FRAC = 0.3;  C.FP_RADIUS = 0.25;
C.BLUE   = [0.25 0.42 0.88];
C.GRAY   = [0.80 0.80 0.80];
C.UNDEC  = [0.60 0.60 0.60];   % marker for fixed points the eigenvalues do not decide
% eigenvector colors, by fixed point
C.ORANGE = [1.00 0.50 0.05];   % origin: slow (node) / unstable (saddle) direction
C.PURPLE = [0.58 0.45 0.86];   % origin: fast (node) / stable (saddle) direction
C.GREEN  = [0.15 0.60 0.25];   % other fixed points: slow direction
C.RED    = [0.85 0.15 0.15];   % other fixed points: fast direction
C.FIG_W  = 1100;  C.FIG_H = 1320;   % figure size (pixels)

% ---- numerical method parameters (see steps 1-5 above) ----
C.FP_GRID   = 9;       % fsolve starting guesses per side
C.FP_RESID  = 1e-8;    % accept a solution if |(x', v')| is below this
C.FP_MERGE  = 1e-3;    % solutions closer than this are the same fixed point
C.JAC_H     = 1e-6;    % finite-difference step
C.ZERO_TOL  = 1e-3;    % real/imaginary parts below this count as 0
C.SIM_DELTA = 0.2;     % initial distance from the fixed point
C.SIM_DIRS  = 8;       % number of initial directions
C.SIM_T     = 2000;    % integration time
C.SIM_EPS   = 1.0;     % leaving this distance means unstable
C.SIM_ASYM  = 0.5;     % shrinking below this fraction of SIM_DELTA means asymptotically stable

% =====================================================================================
% vector field and numerical analysis
% =====================================================================================

function d = field(~, y, b, k)
  d = [y(2); k*y(1) - b*y(2) - y(1)^3];
end

function FP = find_fixed_points(b, k, C)
  % step 1: fsolve from a grid of guesses, keep accurate solutions, merge duplicates
  g = linspace(-C.WIN, C.WIN, C.FP_GRID);
  o = optimset('TolFun', 1e-14, 'TolX', 1e-14, 'MaxIter', 1000, 'Display', 'off');
  cand = zeros(0, 3);                                   % [x, v, residual]
  for x0 = g
    for v0 = g
      [y, fv] = fsolve(@(y) field(0, y, b, k), [x0; v0], o);
      if norm(fv) < C.FP_RESID && all(abs(y) <= C.WIN)
        cand(end+1, :) = [y(:)', norm(fv)];
      end
    end
  end
  cand = sortrows(cand, 3);                             % most accurate first
  FP = zeros(0, 2);
  for c = 1:rows(cand)
    if isempty(FP) || min(hypot(FP(:,1) - cand(c,1), FP(:,2) - cand(c,2))) > C.FP_MERGE
      FP(end+1, :) = cand(c, 1:2);
    end
  end
  % order: the fixed point at the origin (if any) first, then the others by decreasing x
  isO = hypot(FP(:,1), FP(:,2)) < C.FP_MERGE;
  [~, o2] = sort(-FP(:,1));
  o2 = o2(~isO(o2));
  FP = [FP(isO, :); FP(o2, :)];
end

function J = jacobian_fd(p, b, k, h)
  % step 2: central finite differences
  J = zeros(2);
  for m = 1:2
    e = zeros(2, 1);  e(m) = h;
    J(:, m) = (field(0, p(:) + e, b, k) - field(0, p(:) - e, b, k)) / (2*h);
  end
end

function F = analyze(p, b, k, C)
  % steps 2-4 at one fixed point
  F.p = p(:)';
  F.J = jacobian_fd(p, b, k, C.JAC_H);
  lam = eig(F.J);
  re = real(lam);  im = imag(lam);
  re(abs(re) < C.ZERO_TOL) = 0;
  im(abs(im) < C.ZERO_TOL) = 0;
  F.lam = complex(re, im);
  F.isreal = all(im == 0);
  if all(re < 0)
    F.eigstatus = 'asym';
  elseif any(re > 0)
    F.eigstatus = 'unstable';
  else
    F.eigstatus = 'undecided';
  end
  % real eigendirections, ordered: saddle [unstable, stable]; node [slow, fast]; repeated: one
  F.dir_lam = zeros(1, 0);  F.dir_v = zeros(0, 2);
  if F.isreal
    l = sort(re, 'descend')';
    if abs(l(1) - l(2)) < C.ZERO_TOL
      l = l(1);
    elseif l(1) * l(2) >= 0
      [~, o] = sort(abs(l));  l = l(o);
    end
    for m = 1:numel(l)
      [~, ~, W] = svd(F.J - l(m) * eye(2));
      F.dir_lam(end+1) = l(m);
      F.dir_v(end+1, :) = W(:, end)';
    end
  end
end

function [value, isterminal, direction] = leave_ball(~, y, p, r)
  value = r - norm(y(:) - p(:));
  isterminal = 1;
  direction = -1;
end

function s = sim_test(p, b, k, C)
  % step 5, 'simulate' version: returns 'unstable', 'asym', or 'stable'
  o = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, ...
             'Events', @(t, y) leave_ball(t, y, p, C.SIM_EPS));
  s = 'asym';
  for th = 2*pi*(0:C.SIM_DIRS-1) / C.SIM_DIRS
    y0 = p(:) + C.SIM_DELTA * [cos(th); sin(th)];
    [t, Y] = ode45(@(t, y) field(t, y, b, k), [0 C.SIM_T], y0, o);
    r = hypot(Y(:,1) - p(1), Y(:,2) - p(2));
    if t(end) < 0.999 * C.SIM_T || max(r) >= 0.999 * C.SIM_EPS
      s = 'unstable';  return;
    end
    if max(r(t >= 0.9 * C.SIM_T)) >= C.SIM_ASYM * C.SIM_DELTA
      s = 'stable';
    end
  end
end

function s = fp_label(F, status)
  % description of one fixed point from its computed eigenvalues and stability
  re = real(F.lam);
  words = struct('asym', 'asymptotically stable', 'stable', 'stable, not asympt. stable', ...
                 'unstable', 'unstable', 'undecided', 'eigenvalues undecided');
  if strcmp(status, 'undecided'), s = words.undecided; return; end
  if F.isreal && prod(re) < 0, s = 'saddle'; return; end
  if any(F.lam == 0), s = words.(status); return; end
  if ~F.isreal && all(re == 0)
    if strcmp(status, 'stable'), s = 'center'; else, s = words.(status); end
    return;
  end
  if strcmp(status, 'asym'), st = 'stable'; else, st = 'unstable'; end
  if F.isreal, s = [st ' node']; else, s = [st ' spiral']; end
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

% =====================================================================================
% drawing
% =====================================================================================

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

function draw_figure(R, mode, C, fname)
  fig = figure('visible', 'off', 'position', [0 0 C.FIG_W C.FIG_H]);
  [X, Y] = meshgrid(linspace(-C.WIN, C.WIN, 41));
  [SX, SY] = meshgrid(linspace(-C.WIN*0.85, C.WIN*0.85, 6));
  opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'MaxStep', 0.03, ...
                'Events', @(t, y) leave_box(t, y, C.WIN));
  nr = numel(C.KS);  nc = numel(C.BS);
  LEG_H = 0.10;  PW = 0.25;  PH = PW * C.FIG_W / C.FIG_H;
  GX = (1 - nc*PW) / (nc + 1);  GY = (1 - LEG_H - nr*PH) / (nr + 0.6);
  AH = C.AH;

  for i = 1:nr
    for j = 1:nc
      P = R{i, j};  b = P.b;  k = P.k;  FP = P.FP;  nF = rows(FP);
      axes('position', [GX + (j-1)*(PW + GX), LEG_H + (nr - i)*(PH + GY) + 0.3*GY, PW, PH]);
      hold on;

      % ---- background: gray streamlines with small gray arrows ----
      U = Y;  V = k*X - b*Y - X.^3;
      hs = [streamline(X, Y, U, V, SX(:), SY(:)); streamline(X, Y, -U, -V, SX(:), SY(:))];
      set(hs, 'color', C.GRAY, 'linewidth', 0.5);
      for h = hs(:)'
        Z = [get(h, 'xdata')(:), get(h, 'ydata')(:)];
        Z = Z(all(isfinite(Z), 2), :);
        arrow_on(Z, 0.5, b, k, [0.70 0.70 0.70], 0.5*AH);
      end

      % ---- computed eigendirections, and the distance between fixed points ----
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
      S = C.STARTS;
      for q = 1:nF
        if all(real(P.F{q}.lam) == 0)
          if nF > 1
            others = FP([1:q-1, q+1:nF], :);
            off = C.LOOP_FRAC_NEAR(:) * min(hypot(others(:,1) - FP(q,1), others(:,2) - FP(q,2)));
          else
            off = C.LOOP_FRAC_ALONE(:) * C.WIN;
          end
          sx = 1;  if FP(q,1) < -C.FP_MERGE, sx = -1; end   % loop on the outer side
          S = [S; FP(q,1) + sx*off, FP(q,2) + 0*off];
        end
      end

      % ---- blue trajectories (skip ones that run along an eigenvector line) ----
      for p = 1:rows(S)
        Z = orbit(S(p, :), b, k, C.TMAX, opts, [1 -1]);
        if hugs_eigenvector(Z, EL, FP, C.NEAR_DIST, C.NEAR_FRAC, C.FP_RADIUS), continue; end
        plot(Z(:,1), Z(:,2), 'color', C.BLUE, 'linewidth', 1.3);
        arrow_on(Z, 0.3, b, k, C.BLUE, AH);
        arrow_on(Z, 0.7, b, k, C.BLUE, AH);
        plot(S(p,1), S(p,2), 'o', 'markersize', 3.5, ...
             'markerfacecolor', C.BLUE, 'markeredgecolor', [0.1 0.15 0.4]);
      end

      % ---- separatrices of computed saddles: leave along unstable, arrive along stable ----
      for q = 1:nF
        F = P.F{q};
        if ~(F.isreal && prod(real(F.lam)) < 0), continue; end
        vu = F.dir_v(1, :);  vs = F.dir_v(2, :);
        for sgn = [-1 1]
          Z = orbit(FP(q,:) + sgn * 0.01 * vu, b, k, C.TMAX, opts, 1);
          if ~hugs_eigenvector(Z, EL, FP, C.NEAR_DIST, C.NEAR_FRAC, C.FP_RADIUS)
            plot(Z(:,1), Z(:,2), 'color', C.BLUE, 'linewidth', 1.3);
            arrow_on(Z, 0.6, b, k, C.BLUE, AH);
          end
          Z = orbit(FP(q,:) + sgn * 0.01 * vs, b, k, C.TMAX, opts, -1);
          if ~hugs_eigenvector(Z, EL, FP, C.NEAR_DIST, C.NEAR_FRAC, C.FP_RADIUS)
            plot(Z(:,1), Z(:,2), 'color', C.BLUE, 'linewidth', 1.3);
            arrow_on(Z, 0.4, b, k, C.BLUE, AH);
          end
        end
      end

      % ---- dashed eigendirections across the whole window (drawn on top) ----
      % arrows near the fixed point: away from it if lambda > 0, toward it if lambda < 0
      L = min(C.EIG_LEN, 0.68 * dmin);                 % keep neighbors' arrows apart
      for q = 1:nF
        F = P.F{q};
        if norm(FP(q,:)) < C.FP_MERGE, cols = {C.ORANGE, C.PURPLE}; else, cols = {C.GREEN, C.RED}; end
        for m = 1:numel(F.dir_lam)
          v = F.dir_v(m, :);
          E = FP(q,:) + 3*C.WIN * [-v; v];             % longer than the window; axes clip it
          plot(E(:,1), E(:,2), '--', 'color', cols{m}, 'linewidth', 1.6);
          if F.dir_lam(m) ~= 0
            for sgn = [-1 1]
              arrow(FP(q,:) + sgn * 0.65 * L * v, sign(F.dir_lam(m)) * sgn * v, cols{m}, 0.8*AH);
            end
          end
        end
      end

      % ---- fixed point markers: filled = stable, open = unstable, gray = undecided ----
      labels = cell(1, nF);
      for q = 1:nF
        st = P.status.(mode){q};
        labels{q} = fp_label(P.F{q}, st);
        switch st
          case {'asym', 'stable'}, face = 'k';
          case 'unstable',         face = 'w';
          otherwise,               face = C.UNDEC;
        end
        plot(FP(q,1), FP(q,2), 'o', 'markersize', 7.5, 'markerfacecolor', face, ...
             'markeredgecolor', 'k', 'linewidth', 1.3);
      end

      axis([-C.WIN C.WIN -C.WIN C.WIN]);  box on;
      set(gca, 'fontsize', 9, 'layer', 'top');
      title({sprintf('b = %g,  k = %g', b, k), panel_title(labels)}, 'fontsize', 10);
      if i == nr, xlabel('x'); end
      if j == 1, ylabel('v = x'''); end
      hold off;
    end
  end

  % ---- shared legend in the bottom strip ----
  ax = axes('position', [0.05 0.005 0.9 LEG_H - 0.01]);
  hold on;
  h = [plot(nan, nan, '-', 'color', C.GRAY, 'linewidth', 1), ...
       plot(nan, nan, '-', 'color', C.BLUE, 'linewidth', 1.5), ...
       plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'k', 'markeredgecolor', 'k'), ...
       plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', 'w', 'markeredgecolor', 'k')];
  names = {'vector field', 'trajectories', 'stable fixed point', 'unstable fixed point'};
  if strcmp(mode, 'undecided')
    h(end+1) = plot(nan, nan, 'o', 'markersize', 7, 'markerfacecolor', C.UNDEC, 'markeredgecolor', 'k');
    names{end+1} = 'not decided by the eigenvalues';
  end
  h = [h, plot(nan, nan, '--', 'color', C.ORANGE, 'linewidth', 2), ...
          plot(nan, nan, '--', 'color', C.PURPLE, 'linewidth', 2), ...
          plot(nan, nan, '--', 'color', C.GREEN, 'linewidth', 2), ...
          plot(nan, nan, '--', 'color', C.RED, 'linewidth', 2)];
  names = [names, {'origin: slow eigenvector (node) / unstable direction (saddle)', ...
                   'origin: fast eigenvector (node) / stable direction (saddle)', ...
                   'other fixed points: slow eigenvector', ...
                   'other fixed points: fast eigenvector'}];
  axis(ax, 'off');
  lg = legend(h, names, 'location', 'north', 'fontsize', 9);
  set(lg, 'numcolumns', 2);
  legend(ax, 'boxoff');

  print(fig, fname, '-dpng', '-r200');
  close(fig);
end

% =====================================================================================
% main: analyze every panel once, then draw both versions
% =====================================================================================

R = cell(numel(C.KS), numel(C.BS));
out = fopen('stability_results.txt', 'w');
fprintf(out, 'Computed fixed points, eigenvalues, and stability\n');
fprintf(out, '(numerical method and parameters: see the header of stability_phase.m)\n');
for i = 1:numel(C.KS)
  for j = 1:numel(C.BS)
    b = C.BS(j);  k = C.KS(i);
    P.b = b;  P.k = k;
    P.FP = find_fixed_points(b, k, C);
    P.F = cell(1, rows(P.FP));
    P.status.simulate = cell(1, rows(P.FP));
    P.status.undecided = cell(1, rows(P.FP));
    fprintf(out, '\nb = %g, k = %g\n', b, k);
    for q = 1:rows(P.FP)
      F = analyze(P.FP(q,:), b, k, C);
      P.F{q} = F;
      P.status.undecided{q} = F.eigstatus;
      if strcmp(F.eigstatus, 'undecided')
        P.status.simulate{q} = sim_test(F.p, b, k, C);
        how = sprintf('undecided by eigenvalues; simulation: %s', P.status.simulate{q});
      else
        P.status.simulate{q} = F.eigstatus;
        how = sprintf('from eigenvalues: %s', F.eigstatus);
      end
      fprintf(out, '  fixed point (%+.6f, %+.6f)  eigenvalues %s  ->  %s  [%s]\n', ...
              F.p(1), F.p(2), mat2str(F.lam.', 4), fp_label(F, P.status.simulate{q}), how);
    end
    R{i, j} = P;
  end
end
fclose(out);
type('stability_results.txt');

draw_figure(R, 'simulate', C, 'stability_phase_simulate.png');
draw_figure(R, 'undecided', C, 'stability_phase_undecided.png');
