% Numerical analysis for x'' + b x' - k x + x^3 = 0, written as x' = v, v' = k x - b v - x^3.
% Computes the fixed points, eigenvalues, eigendirections, and stability for each (b, k)
% and saves them, so that stability_plot.m can redraw without recomputing.
%
% No analytical results (fixed-point formulas, eigenvalue formulas, stability conditions)
% are used. Numerical method (each value is a named constant below):
%  1. Fixed points: fsolve on (x', v') = (0, 0), started from an FP_GRID x FP_GRID grid of
%     guesses covering the window [-WIN, WIN]^2. Solutions with residual below FP_RESID are
%     kept; solutions closer together than FP_MERGE are counted as one fixed point.
%  2. Linearization: Jacobian of the vector field by central finite differences, step JAC_H.
%  3. Eigenvalues: eig() of the Jacobian. A real or imaginary part smaller than ZERO_TOL in
%     magnitude is treated as 0 (a fixed point where the vector field vanishes to high
%     order, such as x^3, is only located to about 1e-5, which perturbs the eigenvalues).
%     Real eigenvectors: null vector of (J - lambda I), computed with svd().
%  4. Stability from the eigenvalues (Lecture 18, Theorems 1 and 2): all real parts < 0 ->
%     asymptotically stable; some real part > 0 -> unstable; otherwise undecided.
%  5. Undecided fixed points (simulation test): start at distance SIM_DELTA from the fixed
%     point in SIM_DIRS directions and integrate to time SIM_T with ode45. Unstable if the
%     distance ever exceeds SIM_EPS; asymptotically stable if, for every start, the largest
%     distance over the last 10% of the time is below SIM_ASYM * SIM_DELTA; otherwise
%     stable, not asymptotically stable. (A finite-time version of the epsilon-delta
%     definitions of stability and asymptotic stability.)
% Software: GNU Octave (fsolve, eig, svd, ode45).
%
% Run (from the repository root, takes several minutes):
%   octave --no-gui --quiet src/stability_compute.m
% Output (in output/): stability_analysis.mat (read by stability_plot.m), stability_results.txt

1;  % script file, not a function file

% fsolve warns when a starting guess sits where the Jacobian is singular (e.g. x = 0 with
% k = 0); such runs either still converge or are rejected by the residual check.
warning('off', 'Octave:singular-matrix');
warning('off', 'Octave:nearly-singular-matrix');

% results go to output/ next to src/, wherever the script is run from
SRC_DIR = fileparts(mfilename('fullpath'));
if isempty(SRC_DIR), SRC_DIR = pwd; end
OUT_DIR = fullfile(SRC_DIR, '..', 'output');

% ---- parameter values and window ----
C.BS  = [-2.5, 0, 2.5];    % values of b
C.KS  = [0.5, 0, -0.5];    % values of k
C.WIN = 1.5;               % window [-WIN, WIN]^2 in (x, v)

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
  % step 5: returns 'unstable', 'asym', or 'stable'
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

function R = compute_all(C, simfun)
  % analyze every (b, k); simfun(p, b, k) decides the fixed points the eigenvalues leave open
  R = cell(numel(C.KS), numel(C.BS));
  for i = 1:numel(C.KS)
    for j = 1:numel(C.BS)
      b = C.BS(j);  k = C.KS(i);
      P = struct('b', b, 'k', k);
      P.FP = find_fixed_points(b, k, C);
      n = rows(P.FP);
      P.F = cell(1, n);
      P.status = struct('eig', {cell(1, n)}, 'simulate', {cell(1, n)});
      P.label  = struct('eig', {cell(1, n)}, 'simulate', {cell(1, n)});
      for q = 1:n
        F = analyze(P.FP(q,:), b, k, C);
        P.F{q} = F;
        P.status.eig{q} = F.eigstatus;
        if strcmp(F.eigstatus, 'undecided')
          P.status.simulate{q} = simfun(F.p, b, k);
        else
          P.status.simulate{q} = F.eigstatus;
        end
        P.label.eig{q} = fp_label(F, P.status.eig{q});
        P.label.simulate{q} = fp_label(F, P.status.simulate{q});
      end
      R{i, j} = P;
    end
  end
end

function write_results(R, fname)
  out = fopen(fname, 'w');
  fprintf(out, 'Computed fixed points, eigenvalues, and stability\n');
  fprintf(out, '(numerical method and parameters: see the header of stability_compute.m)\n');
  for i = 1:rows(R)
    for j = 1:columns(R)
      P = R{i, j};
      fprintf(out, '\nb = %g, k = %g\n', P.b, P.k);
      for q = 1:rows(P.FP)
        F = P.F{q};
        if strcmp(F.eigstatus, 'undecided')
          how = sprintf('undecided by eigenvalues; simulation: %s', P.status.simulate{q});
        else
          how = sprintf('from eigenvalues: %s', F.eigstatus);
        end
        fprintf(out, '  fixed point (%+.6f, %+.6f)  eigenvalues %s  ->  %s  [%s]\n', ...
                F.p(1), F.p(2), mat2str(F.lam.', 4), P.label.simulate{q}, how);
      end
    end
  end
  fclose(out);
end

% ---- main (set DEFINE_ONLY = 1 before source() to load the functions without running) ----
if ~exist('DEFINE_ONLY', 'var') || ~DEFINE_ONLY
  R = compute_all(C, @(p, b, k) sim_test(p, b, k, C));
  if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
  save('-v7', fullfile(OUT_DIR, 'stability_analysis.mat'), 'R', 'C');
  write_results(R, fullfile(OUT_DIR, 'stability_results.txt'));
  type(fullfile(OUT_DIR, 'stability_results.txt'));
end
