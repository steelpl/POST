function cfg = config_POST()
%CONFIG_POST Paths and settings for the POST toolkit (edit here, not in the scripts).
%
%   cfg = config_POST() also adds the 'functions' folder to the path.

cfg.root = fileparts(mfilename('fullpath'));
addpath(fullfile(cfg.root, 'functions'));

% ---- Folders and files ---------------------------------------------------
cfg.inputDir    = fullfile(cfg.root, 'Input');
cfg.outputDir   = fullfile(cfg.root, 'Output');
cfg.stationFile = fullfile(cfg.inputDir, 'DS_HRS.mat');       % variable 'DS'
cfg.demFile     = fullfile(cfg.inputDir, 'MD_005.tif');       % DEM, 0.05 deg
cfg.cnFile      = fullfile(cfg.inputDir, 'HWSD_CN_MD.tif');   % Curve Number, 0.05 deg
cfg.smCalFile   = fullfile(cfg.inputDir, 'SM_CCI_cal_10.mat');  % rows x cols x days
cfg.rainCalFile = fullfile(cfg.inputDir, 'P_AWAP_cal_10.mat');
cfg.smValFile   = fullfile(cfg.inputDir, 'SM_CCI_val_25.mat');
cfg.rainValFile = fullfile(cfg.inputDir, 'P_AWAP_val_25.mat');
cfg.hrsDir      = fullfile(cfg.inputDir, 'HRS_all');          % <station ID>.csv
cfg.parFile     = fullfile(cfg.outputDir, 'Optimised_pars.mat');
cfg.scoreFile   = fullfile(cfg.outputDir, 'Scores.mat');

% ---- Periods -------------------------------------------------------------
cfg.valStart = [1991 1 1];     % validation period (daily, day ends 09:00 for AWAP)
cfg.valEnd   = [2015 12 31];

% ---- Parallel computing --------------------------------------------------
% 'stations': parfor over stations, serial ga (recommended)
% 'ga'      : stations in sequence, ga evaluates its population in parallel
%             (original behaviour)
% 'none'    : no parallel pool
cfg.parallelMode = 'stations';
cfg.nWorkersCal  = 20;
cfg.nWorkersVal  = 6;

% ---- Calibration ---------------------------------------------------------
cfg.maxLag    = 30;        % upper limit of p (days)
cfg.solver    = 'auto';    % 'auto' (ga if installed, else base-MATLAB fallback), 'ga', 'fallback'
cfg.gaDisplay = 'final';
cfg.gaPlot    = false;     % original showed gaplotbestf for every station
cfg.rngSeed   = [];        % e.g. 1 for reproducible ga runs; [] = not seeded

% ---- Model options -------------------------------------------------------
% 'legacy': runoff of each isochrone band multiplied by its number of cells,
%           as in the released code and Kim et al. (2018). 'volume': plain
%           runoff volume. See README before changing.
cfg.areaScaling = 'legacy';

% ---- Skill scores --------------------------------------------------------
cfg.Thr = 0.01;            % top 1% exceedance threshold
cfg.scoreNaN = 'legacy';   % 'legacy' or 'exclude' (drop days without obs/sim)
cfg.plotStation = 6;       % station number used by step4

end
