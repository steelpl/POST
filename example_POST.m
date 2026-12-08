%% POST example: calibrate and validate on a synthetic catchment
% Runs with base MATLAB only, in seconds (also in MATLAB Online).
% No input data or TopoToolbox needed: the flow network, rainfall, soil
% moisture and "observed" flow are generated here. ga (Global Optimization
% Toolbox) is used if installed; otherwise a base-MATLAB search
% (cfg.solver = 'fallback'). This example shows how the model works; it
% does not reproduce the results of Kim et al. (2018), which need the
% Murray-Darling Basin data described in README.md.

clear; close all; clc
cfg = config_POST();          % also adds functions/ to the path
cfg.parallelMode = 'none';
cfg.rngSeed = 1;              % reproducible calibration
cfg.Thr = 0.05;               % top 5% for a one-year validation period
cfg.maxLag = 8;               % small search space keeps the demo fast
% cfg.solver = 'fallback';    % uncomment to run without ga

%% 1) Synthetic catchment and forcing (2 years: 1 calibration, 1 validation)
[topo, row, col] = post_synthetic_catchment(20, 20, 1, 50);
C = prep_catchment(topo, row, col);
nCell = numel(C.uIdx);
nCal = 365; nVal = 365; nT = nCal + nVal;
[SM, Rain] = post_synthetic_forcing(nCell, nT, 2);

%% 2) "Observed" flow from known parameters plus noise
Mdl = post_build_model(C, SM, Rain, cfg.maxLag);
truePars = [0.40, 8.0, min(4, Mdl.maxDays)];
Qtrue = post_simulate(truePars, Mdl, cfg.areaScaling);
rng(3, 'twister');
Qobs = Qtrue .* exp(0.3 * randn(nT, 1)) + 0.02 * mean(Qtrue) * rand(nT, 1);

%% 3) Calibration (first year)
MdlCal = post_build_model(C, SM(:, 1:nCal), Rain(:, 1:nCal), cfg.maxLag);
tic
[optPars, Rcal, solverUsed] = fun_opt_para(MdlCal, Qobs(1:nCal), cfg);
tCal = toc;

%% 4) Validation (second year)
Qsim = post_simulate(optPars, Mdl, cfg.areaScaling);
iv = nCal+1:nT;
Rval = post_corr(Qobs(iv), Qsim(iv));
abcd = post_contingency(Qobs(iv), Qsim(iv), cfg.Thr);
sk = post_skill_scores(abcd);

fprintf('Catchment: %d cells, %d flow edges, max lag bound %d days\n', ...
    nCell, numel(C.giver), MdlCal.maxDays);
fprintf('Solver: %s (%.1f s)\n\n', solverUsed, tCal);
fprintf('            alpha    beta      p\n');
fprintf('true      %7.3f %7.2f %6d\n', truePars);
fprintf('estimated %7.3f %7.2f %6d\n\n', optPars(1), optPars(2), round(optPars(3)));
fprintf('R calibration %.3f, R validation %.3f\n', Rcal, Rval);
fprintf('Top %g%% events (validation): hits %d, false alarms %d, misses %d\n', ...
    100*cfg.Thr, abcd(1), abcd(2), abcd(3));
fprintf('POD %.2f, FOH %.2f, PSS %.2f\n', sk(4), sk(3), sk(5));

%% 5) Figure
figure('Name', 'POST example', 'Color', 'w', 'Position', [100 100 1000 650]);

subplot(2, 3, 1)
[~, Tt] = post_max_travel_days(C);
Z = NaN(topo.siz); Z(C.uIdx) = Tt / 24;
imagesc(Z, 'AlphaData', ~isnan(Z)); axis image off; hold on
plot(col, row, 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 12)
cb = colorbar; cb.Label.String = 'NRCS lag to outlet (days)';
title('Synthetic catchment')

subplot(2, 3, [2 3])
d = 1:nT;
plot(d, Qobs / 1e6, 'Color', [0.6 0.6 0.6]); hold on
plot(d, Qsim / 1e6, 'b')
xline(nCal + 0.5, 'k--', 'calibration | validation');
xlabel('Day'); ylabel('Q (10^6 m^3/day)')
legend('Observed (synthetic)', 'Simulated', 'Location', 'northwest'); box off
title('Daily flow')

subplot(2, 3, 4)
plot(mean(Rain, 1), 'Color', [0.2 0.5 0.8]); xlim([1 nT]); box off
xlabel('Day'); ylabel('Catchment rain (mm/day)'); title('Forcing')

subplot(2, 3, 5)
nv = sum(~isnan(SM), 1); s = SM; s(isnan(s)) = 0;
plot(sum(s, 1) ./ nv, 'Color', [0.4 0.6 0.2]); xlim([1 nT]); box off
xlabel('Day'); ylabel('Mean soil moisture (m^3/m^3)')

subplot(2, 3, 6)
thrO = post_ecdf_threshold(Qobs(iv), 1 - cfg.Thr);
thrS = post_ecdf_threshold(Qsim(iv), 1 - cfg.Thr);
plot(Qobs(iv) / 1e6, Qsim(iv) / 1e6, '.', 'Color', [0.3 0.3 0.3]); hold on
xline(thrO / 1e6, 'r--'); yline(thrS / 1e6, 'b--'); box off
xlabel('Observed (10^6 m^3/day)'); ylabel('Simulated (10^6 m^3/day)')
title(sprintf('Validation, R = %.2f', Rval))
