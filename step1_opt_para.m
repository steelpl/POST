clear; close all; clc
%% ========================================================================
%%   This Matlab script optimises three parameters (alpha, beta and p) over HRSs
%%
%%   INPUTS
%%   1) Station information (Input\DS_HRS.mat) including
%%      (1) station ID, (2) statin name, (3) lat., (4) lon., (5) elevation (m, asl) 
%%      (6) row# in DEM, (7) col# in DEM, (8) area (km^2), 
%%      (9) time series (date number, discharge(m^3/sec), rainfall (mm/day))
%%   2) DEM (Input\MD_005.tif) at 0.05 degree 
%%   3) Soil moisture data (Input\SM_CCI_cal_10.mat) at 0.05 degree 
%%   4) Rainfall data (Input\P_AWAP_cal_10.mat) at 0.05 degree 
%%   5) Curve Number (Input\HWSD_CN_MD.tif )at 0.05 degree 
%%   OUTPUTS
%%   1) Maxtix including calibrated three parameters (alpha, beta and p) and maximised R (Output\Optimised_pars.mat)
%% 
%%   It calls the following functions:
%%   fun_opt_para.m
%% 
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

%% Loading infromation from HRS

load('Input\DS_HRS.mat') % This matrix to be prepared in advance with following sequence
% (1) station ID, (2) statin name, (3) lat., (4) lon., (5) elevation (m, asl) 
% (6) row# in DEM, (7) col# in DEM, (8) area (km^2), 
% (9) time series (date number, discharge(m^3/sec), rainfall (mm/day))

%% Opening parallel pool for optimizing parameters

noWorkers = 20; % Number of workers depending on computer capacity

parPool = gcp('nocreate');
if isempty(parPool); parpool('local',noWorkers); end

%% Optimizing three parameters by maximizing R b/w obs and sim

Par_all = NaN(size(DS,1),5);
for i = 1:size(DS,1)
    
    [optPars, maxR] = fun_opt_para(DS(i, :));
    
    Par_all(i,:) = [i, optPars, maxR];
    
    disp(['Stn#: ', num2str(i),'  ',DS{i, 2}, '  maxFit: ', num2str(maxR,3)]);
    
    disp(sprintf(['Alpha: ', num2str(optPars(2),3),...
        '  Beta: ', num2str(optPars(3),3),...
        '  p: ',num2str(optPars(1),3),'\n']));
end 

save('Output\Optimised_pars.mat','Par_all','-v7.3');

delete(parPool);