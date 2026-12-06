clear; close all; clc
%% ========================================================================
%%   Step 1: optimise alpha, beta and p for every HRS (calibration period)
%%
%%   INPUTS (paths in config_POST.m)
%%   1) Station table (Input/DS_HRS.mat, variable DS):
%%      (1) station ID, (2) station name, (3) lat., (4) lon., (5) elevation (m, asl)
%%      (6) row# in DEM, (7) col# in DEM, (8) area (km^2),
%%      (9) time series (date number, discharge (m^3/s), rainfall (mm/day))
%%   2) DEM (Input/MD_005.tif), 0.05 degree
%%   3) Soil moisture (Input/SM_CCI_cal_10.mat), 0.05 degree, rows x cols x days
%%   4) Rainfall (Input/P_AWAP_cal_10.mat), 0.05 degree, rows x cols x days
%%   5) Curve Number (Input/HWSD_CN_MD.tif), 0.05 degree
%%   OUTPUT
%%   Output/Optimised_pars.mat: Par_all = [station#, alpha, beta, p, maxR]
%%
%%   Requires TopoToolbox and the Global Optimization Toolbox (ga).
%%   Original: Seokhyeon Kim, UNSW, 2017 (v1.0). Refactored 2026 (v2.0).
%% ========================================================================

cfg = config_POST();

%% Station table, topography and gridded inputs (loaded once)
S = load(cfg.stationFile); DS = S.DS; clear S
nStn = size(DS, 1);

topo = prep_topography(cfg);

SM = load_single_var(cfg.smCalFile);   SM = reshape(SM, [], size(SM, 3));
P  = load_single_var(cfg.rainCalFile); P  = reshape(P,  [], size(P,  3));

%% Per-station catchment and model inputs
Mdl = cell(nStn, 1);
Qobs = cell(nStn, 1);
for i = 1:nStn
    C = prep_catchment(topo, DS{i, 6}, DS{i, 7});
    Mdl{i} = post_build_model(C, SM(C.uIdx, :), P(C.uIdx, :), cfg.maxLag);
    Qobs{i} = double(DS{i, 9}(:, 2)) * 3600 * 24;   % m^3/s -> m^3/day
    if numel(Qobs{i}) ~= Mdl{i}.nT
        error('Station %d (%s): %d discharge days vs %d gridded days.', ...
            i, DS{i, 2}, numel(Qobs{i}), Mdl{i}.nT);
    end
end
clear SM P topo

%% Calibration
pool = open_pool(cfg.parallelMode, cfg.nWorkersCal);
res = NaN(nStn, 4);
if strcmpi(cfg.parallelMode, 'stations')
    parfor i = 1:nStn
        [optPars, maxR] = fun_opt_para(Mdl{i}, Qobs{i}, cfg);
        res(i, :) = [optPars, maxR];
    end
else
    for i = 1:nStn
        [optPars, maxR] = fun_opt_para(Mdl{i}, Qobs{i}, cfg);
        res(i, :) = [optPars, maxR];
    end
end

Par_all = [(1:nStn)', res];   % station#, alpha, beta, p, maxR
for i = 1:nStn
    fprintf('Stn#: %d  %s  maxFit: %.3g\nAlpha: %.3g  Beta: %.3g  p: %d\n\n', ...
        i, DS{i, 2}, Par_all(i, 5), Par_all(i, 2), Par_all(i, 3), Par_all(i, 4));
end

if ~exist(cfg.outputDir, 'dir'); mkdir(cfg.outputDir); end
save(cfg.parFile, 'Par_all', '-v7.3');

if ~isempty(pool); delete(pool); end

%% ------------------------------------------------------------------------
function pool = open_pool(mode, nWorkers)
pool = [];
if strcmpi(mode, 'none'); return; end
if isempty(gcp('nocreate'))
    pool = parpool('local', nWorkers);   % closed at the end of the script
end
end
