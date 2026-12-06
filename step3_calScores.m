clear; close all; clc
%% ========================================================================
%%   Step 3: contingency-table skill scores for the validation period
%%
%%   INPUTS
%%   1) Optimised parameters (Output/Optimised_pars.mat)
%%   2) Validation results (Output/<station#>.mat)
%%   OUTPUT
%%   Output/Scores.mat: Scr.pr = [alpha, beta, p, R], Scr.sc = [hits, FA, misses, CR]
%%
%%   Original: Seokhyeon Kim, UNSW, 2017 (v1.0). Refactored 2026 (v2.0).
%% ========================================================================

cfg = config_POST();
S = load(cfg.parFile); Par_all = S.Par_all; clear S
nStn = size(Par_all, 1);

R_all = NaN(nStn, 1);
abcd = NaN(nStn, 4);
for i = 1:nStn
    S = load(fullfile(cfg.outputDir, sprintf('%d.mat', Par_all(i, 1))));
    obs = S.valResults{1, 9}(:, 2);
    sim = S.valResults{1, 9}(:, 3);
    R_all(i) = post_corr(obs, sim);
    abcd(i, :) = post_contingency(obs, sim, cfg.Thr, cfg.scoreNaN);
end

Scr.pr = [Par_all(:, 2:4), R_all];
Scr.sc = abcd;
save(cfg.scoreFile, 'Scr', '-v7.3');
