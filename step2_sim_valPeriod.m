clear; close all; clc
%% ========================================================================
%%   This Matlab script simulates Q for the validation period using three parameters over HRSs
%%
%%   INPUTS
%%   1) Station information (Input\DS_HRS.mat) including
%%      (1) station ID, (2) statin name, (3) lat., (4) lon., (5) elevation (m, asl)
%%      (6) row# in DEM, (7) col# in DEM, (8) area (km^2),
%%      (9) time series (date number, discharge(m^3/sec), rainfall (mm/day))
%%   2) Optimised parameters (Output\Optimised_pars.mat)
%%   3) DEM (Input\MD_005.tif) at 0.05 degree
%%   4) Soil moisture data (Input\SM_CCI_val_25.mat) at 0.05 degree
%%   5) Rainfall data (Input\P_AWAP_val_25.mat) at 0.05 degree
%%   6) Curve Number (Input\HWSD_CN_MD.tif )at 0.05 degree
%%   OUTPUTS
%%   1) Simulated Q and R b/w obs and sim (Output\(Station #).mat)
%%
%%   It calls the following functions:
%%   fun_sim_valPeriod.m
%%   TopoToolbox (https://topotoolbox.wordpress.com/)
%%      - Schwanghart, W., & Scherler, D. (2014). Short Communication: TopoToolbox 2-MATLAB-based
%%        software for topographic analysis and modeling in Earth surface sciences. Earth Surface Dynamics, 2(1), 1.
%% 
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

load('Input\DS_HRS.mat') % 'DS'
load('Output\Optimised_pars.mat') % 'Par_all'

%% Opening parallel pool for simulating Q in validation period

noWorkers = 6; % Number of workers depending on computer capacity

parPool = gcp('nocreate');
if isempty(parPool); parpool('local',noWorkers); end

%% Simulating Q over validation period using optimised parameters

parfor i = 1:size(DS,1)
    fun_sim_valPeriod(DS(i, :), Par_all(i,:));
    
end

delete(parPool);