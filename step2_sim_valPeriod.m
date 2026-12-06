clear; close all; clc
%% ========================================================================
%%   Step 2: simulate Q over the validation period with the optimised parameters
%%
%%   INPUTS (paths in config_POST.m)
%%   1) Station table (Input/DS_HRS.mat)
%%   2) Optimised parameters (Output/Optimised_pars.mat)
%%   3) DEM (Input/MD_005.tif), Curve Number (Input/HWSD_CN_MD.tif)
%%   4) Soil moisture (Input/SM_CCI_val_25.mat) and rainfall (Input/P_AWAP_val_25.mat)
%%   5) HRS discharge (Input/HRS_all/<station ID>.csv, http://www.bom.gov.au/waterdata/)
%%   OUTPUT
%%   Output/<station#>.mat (variable valResults)
%%
%%   Requires TopoToolbox.
%%   Original: Seokhyeon Kim, UNSW, 2017 (v1.0). Refactored 2026 (v2.0).
%% ========================================================================

cfg = config_POST();

S = load(cfg.stationFile); DS = S.DS;
S = load(cfg.parFile); Par_all = S.Par_all; clear S
nStn = size(DS, 1);

%% Dates of the validation period (AWAP day D: D-1 09:00 to D 09:00)
dn0 = datenum(cfg.valStart(1), cfg.valStart(2), cfg.valStart(3), 9, 0, 0);
dn1 = datenum(cfg.valEnd(1), cfg.valEnd(2), cfg.valEnd(3), 9, 0, 0);
dateNum = (dn0:dn1)';

%% Topography and gridded inputs (loaded once)
topo = prep_topography(cfg);
SM = load_single_var(cfg.smValFile);   SM = reshape(SM, [], size(SM, 3));
P  = load_single_var(cfg.rainValFile); P  = reshape(P,  [], size(P,  3));
if size(SM, 2) ~= numel(dateNum)
    error('Validation grids have %d days; the period %s to %s has %d.', size(SM, 2), ...
        datestr(dn0, 'yyyy-mm-dd'), datestr(dn1, 'yyyy-mm-dd'), numel(dateNum));
end

Mdl = cell(nStn, 1);
Qobs = cell(nStn, 1);
for i = 1:nStn
    C = prep_catchment(topo, DS{i, 6}, DS{i, 7});
    Mdl{i} = post_build_model(C, SM(C.uIdx, :), P(C.uIdx, :), cfg.maxLag);
    q = read_hrs_daily(fullfile(cfg.hrsDir, [DS{i, 1}, '.csv']), dateNum);
    Qobs{i} = q * 3600 * 24;   % m^3/s -> m^3/day
end
clear SM P topo

%% Simulation
if ~exist(cfg.outputDir, 'dir'); mkdir(cfg.outputDir); end
outFiles = arrayfun(@(k) fullfile(cfg.outputDir, sprintf('%d.mat', k)), Par_all(:, 1), ...
    'UniformOutput', false);

pool = [];
if ~strcmpi(cfg.parallelMode, 'none') && isempty(gcp('nocreate'))
    pool = parpool('local', cfg.nWorkersVal);
end
parfor i = 1:nStn
    fun_sim_valPeriod(Mdl{i}, Par_all(i, 2:4), Qobs{i}, dateNum, DS(i, 1:8), outFiles{i}, cfg);
    fprintf('%s completed\n', DS{i, 2});
end
if ~isempty(pool); delete(pool); end
