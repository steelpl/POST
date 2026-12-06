function [optPars, maxR] = fun_opt_para(Mdl, Q, cfg)
%FUN_OPT_PARA Calibrate alpha, beta and p of one station with a genetic algorithm.
%
%   [optPars, maxR] = fun_opt_para(Mdl, Q, cfg)
%
%   Mdl   model struct from post_build_model (calibration period)
%   Q     nT x 1 observed flow (m^3/day), aligned with the model days
%   cfg   struct from config_POST
%
%   optPars = [alpha, beta, p]; maxR = Pearson R between observed and
%   simulated flow, excluding the first p days (spin-up). Requires the
%   Global Optimization Toolbox (ga).

if numel(Q) ~= Mdl.nT
    error('fun_opt_para:size', 'Q has %d days but the model inputs have %d.', numel(Q), Mdl.nT);
end
Q = double(Q(:));
maxDays = Mdl.maxDays;
if ~isempty(cfg.rngSeed); rng(cfg.rngSeed); end   % same seed for every station

options = optimoptions('ga', 'Display', cfg.gaDisplay);
if cfg.gaPlot
    options.PlotFcn = {@gaplotbestf};
end
options.UseParallel = strcmpi(cfg.parallelMode, 'ga');
options.InitialPopulationMatrix = [0.42, 6.66, maxDays]; % (alpha, beta, p)
options.FunctionTolerance = 1e-03;

LB = [0, 3, 1];
UB = [2, 30, maxDays];

cost = @(x) calib_cost(x, Mdl, Q, cfg.areaScaling);
optPars = ga(cost, 3, [], [], [], [], LB, UB, [], 3, options);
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
