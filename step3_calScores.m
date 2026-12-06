clear; close all; clc
%% ========================================================================
%%   This Matlab script calculates contingency table based skill scores
%%
%%   INPUTS
%%   1) Optimised parameters (alpha, beta and p) (Output\Optimised_pars.mat)
%%   OUTPUTS
%%   1) Calculated scores (Output\Scores.mat)
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

%% Initial setting and loading necessary datasets

Thr = 0.01; % top 1% threshold

load('Output\Optimised_pars.mat') 

%% Calculating contengency table based skill scores
    
R_all = NaN(size(Par_all,1),1); 
abcd = NaN(size(Par_all,1),4); 
for i = 1:size(Par_all,1)
    
    load(['Output\',num2str(i),'.mat']) % station number in sequence
    
    obs=valResults{1, 9}(:,2); sim=valResults{1, 9}(:,3);        
    maxR = corr(obs,sim,'type','Pearson','rows','pairwise');
    
    R_all(i,1) = maxR;       
    
try    
    [fo, xo] = ecdf(obs);  % for observation
    [~, tempIdx] = min(abs((1-Thr) - fo));
    thrObs = xo(tempIdx,1);    
    
    [fs, xs] = ecdf(sim);  % for simulation
    [~, tempIdx] = min(abs((1-Thr) - fs));
    thrSim = xs(tempIdx,1);        
    
    sim_bin = zeros(size(sim,1),1);
    sim_bin(sim > thrSim) = 1;
    
    obs_bin = zeros(size(obs,1),1);
    obs_bin(obs > thrObs) = 1;
    
    % 2 x 2 contingency table
    a = find(sim_bin == 1 & obs_bin == 1); a = size(a,1); % hits
    b = find(sim_bin == 1 & obs_bin == 0); b = size(b,1); % false alarms
    c = find(sim_bin == 0 & obs_bin == 1); c = size(c,1); % misses
    d = find(sim_bin == 0 & obs_bin == 0); d = size(d,1); % correct rejection    
    
catch
    a = NaN; b = NaN; c = NaN; d = NaN;    
    
end

abcd(i,:) = [a,b,c,d];

end

Scr.pr = [Par_all(:,2:4),R_all];
Scr.sc = abcd;

save('Output\Scores.mat','Scr','-v7.3');