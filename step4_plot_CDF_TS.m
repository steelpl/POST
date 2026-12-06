clear; close all; clc
%% ========================================================================
%%   Step 4: CDFs and time series of observed and simulated Q for one station
%%
%%   INPUTS
%%   1) Validation results (Output/<station#>.mat)
%%   2) Scores (Output/Scores.mat)
%%   OUTPUT
%%   Output/CDF_<station ID>.tif and Output/TS_<station ID>.tif
%%
%%   Original: Seokhyeon Kim, UNSW, 2017 (v1.0). Refactored 2026 (v2.0).
%% ========================================================================

cfg = config_POST();
stnNo = cfg.plotStation;
Thr = cfg.Thr;

S = load(fullfile(cfg.outputDir, sprintf('%d.mat', stnNo))); valResults = S.valResults;
S = load(cfg.scoreFile); Scr = S.Scr; clear S

%% Scores of the selected station
sk = post_skill_scores(Scr.sc);              % PC, TS, FOH, POD, PSS
scores_all = [Scr.pr(:, 4), sk, Scr.sc];     % R, PC, TS, FOH, POD, PSS, a, b, c, d
scores_all = scores_all(stnNo, :);

%% Thresholds
dateNum = valResults{1, 9}(:, 1);
obs = valResults{1, 9}(:, 2);
sim = valResults{1, 9}(:, 3);
[thrObs, fo, xo] = post_ecdf_threshold(obs, 1 - Thr);
[thrSim, fs, xs] = post_ecdf_threshold(sim, 1 - Thr);

%% CDFs of observation and simulation
figure('units', 'normalized', 'outerposition', [0 0 1 1])
o1 = plot(xo, fo, 'r-', 'Linewidth', 1); hold on
plot([0, thrObs], [1-Thr, 1-Thr], 'k--', 'Linewidth', 0.5);
o2 = plot([thrObs, thrObs], [0, 1-Thr], 'r--', 'Linewidth', 0.5);
s1 = plot(xs, fs, 'b-', 'Linewidth', 1);
plot([0, thrSim], [1-Thr, 1-Thr], 'k--', 'Linewidth', 0.5);
s2 = plot([thrSim, thrSim], [0, 1-Thr], 'b--', 'Linewidth', 0.5);
hold off
ylabel('CDFs of Obs/Sim');
xlabel('Q^{obs/sim} (m^3/day)');
pct = sprintf('top %g%% CDF', 100*Thr);
hlego = legend([o1, o2, s1, s2], 'Observation', ['Threshold for Obs (', pct, ')'], ...
    'Simulation', ['Threshold for Sim (', pct, ')'], 'Location', 'best', 'Orientation', 'vertical');
set(hlego, 'Interpreter', 'none')
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 12)
saveas(gcf, fullfile(cfg.outputDir, ['CDF_', valResults{1, 1}]), 'tif');

%% Time series of observation and simulation
close all
xData = datenum(1991:5:2016, 1, 1)';
xLimit = [xData(1), xData(end)];

f = figure('units', 'normalized', 'outerposition', [0 0 1 1]);
t = uitable(f, 'Data', round(scores_all(1, 1:6), 4), ...
    'ColumnName', {'R', 'PC', 'TS', 'FOH', 'POD', 'PSS'}, 'RowName', {'Scores'});
set(t, 'units', 'normalized', 'position', [0.595 0.925 0.31 0.075])

series = {obs, thrObs, 'r-', 'Q^{obs} (m^3/day)', 'Observed Q'; ...
          sim, thrSim, 'b-', 'Q^{sim} (m^3/day)', 'Simulated Q'};
for k = 1:2
    subplot(2, 1, k)
    h1 = plot(dateNum, series{k, 1}, series{k, 3}, 'Linewidth', 0.5); hold on
    h2 = plot(xLimit, [series{k, 2}, series{k, 2}], 'k--', 'Linewidth', 1); hold off
    ylabel(series{k, 4});
    set(gca, 'XLim', xLimit, 'XTick', xData, 'XTickLabel', datestr(xData, 'yyyy'))
    hlego = legend([h1, h2], series{k, 5}, sprintf('Threshold (top %g%%)', 100*Thr), ...
        'Location', 'northwest', 'Orientation', 'horizontal');
    set(hlego, 'Interpreter', 'none')
end
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 12)
saveas(gcf, fullfile(cfg.outputDir, ['TS_', valResults{1, 1}]), 'tif');
