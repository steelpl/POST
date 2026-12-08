function [optPars, maxR, solverUsed] = fun_opt_para(Mdl, Q, cfg)
%FUN_OPT_PARA Calibrate alpha, beta and p of one station.
%
%   [optPars, maxR, solverUsed] = fun_opt_para(Mdl, Q, cfg)
%
%   Mdl   model struct from post_build_model (calibration period)
%   Q     nT x 1 observed flow (m^3/day), aligned with the model days
%   cfg   struct from config_POST
%
%   optPars = [alpha, beta, p]; maxR = Pearson R between observed and
%   simulated flow, excluding the first p days (spin-up).
%
%   cfg.solver selects the optimiser:
%   'auto'     ga if the Global Optimization Toolbox is installed and
%              licensed, otherwise 'fallback' (default)
%   'ga'       genetic algorithm with integer p, as in the original code
%   'fallback' base MATLAB only: for each p = 1..maxDays, bounded
%              fminsearch over (alpha, beta) from (0.42, 6.66); the best p
%              is kept. Bounds are enforced by x = LB + (UB-LB)(1+sin z)/2.

if numel(Q) ~= Mdl.nT
    error('fun_opt_para:size', 'Q has %d days but the model inputs have %d.', numel(Q), Mdl.nT);
end
Q = double(Q(:));
maxDays = Mdl.maxDays;
if ~isempty(cfg.rngSeed); rng(cfg.rngSeed); end   % same seed for every station

solver = 'auto';
if isfield(cfg, 'solver') && ~isempty(cfg.solver); solver = cfg.solver; end
switch lower(solver)
    case 'auto'
        if has_ga(); solverUsed = 'ga'; else; solverUsed = 'fallback'; end
    case {'ga', 'fallback'}
        solverUsed = lower(solver);
    otherwise
        error('fun_opt_para:solver', 'cfg.solver must be ''auto'', ''ga'' or ''fallback''.');
end

LB = [0, 3, 1];
UB = [2, 30, maxDays];
x0 = [0.42, 6.66];
cost = @(x) calib_cost(x, Mdl, Q, cfg.areaScaling);

if strcmp(solverUsed, 'ga')
    options = optimoptions('ga', 'Display', cfg.gaDisplay);
    if cfg.gaPlot
        options.PlotFcn = {@gaplotbestf};
    end
    options.UseParallel = strcmpi(cfg.parallelMode, 'ga');
    options.InitialPopulationMatrix = [x0, maxDays]; % (alpha, beta, p)
    options.FunctionTolerance = 1e-03;
    optPars = ga(cost, 3, [], [], [], [], LB, UB, [], 3, options);
else
    optPars = fallback_search(cost, LB(1:2), UB(1:2), maxDays, x0);
end
maxR = -cost(optPars);

end

function f = calib_cost(pars, Mdl, Q, areaScaling)
p = round(pars(3));
sim = post_simulate(pars, Mdl, areaScaling);
R = post_corr(Q(p+1:end), sim(p+1:end));
if isnan(R)
    f = 1;  % worst value; the original passed NaN to ga
else
    f = -R;
end
end

function tf = has_ga()
tf = exist('ga', 'file') == 2 && license('test', 'GADS_Toolbox');
end

function x = fallback_search(cost, lb, ub, maxDays, x0)
% Bounded Nelder-Mead over (alpha, beta) for every integer p.
opts = optimset('TolX', 1e-4, 'TolFun', 1e-6, 'MaxFunEvals', 400, ...
    'MaxIter', 400, 'Display', 'off');
toX = @(z) lb + (ub - lb) .* (1 + sin(z)) / 2;
z0 = asin(2 * (x0 - lb) ./ (ub - lb) - 1);
best = Inf;
x = [x0, 1];
for p = 1:maxDays
    [z, fv] = fminsearch(@(z) cost([toX(z), p]), z0, opts);
    if fv < best
        best = fv;
        x = [toX(z), p];
    end
end
end
