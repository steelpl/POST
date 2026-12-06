clear; close all; clc
%% ========================================================================
%%   This Matlab script plots CDFs and time series of observed and simulated Q
%%
%%   INPUTS
%%   1) Simulation results for validation period (Output\(Station #).mat)
%%   2) Calculated scores (Output\Scores.mat)
%%   OUTPUTS
%%   1) plots of CDFs and time series of observed and simulated Q (Output\CDF_*.tif & TS_*.tif)
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

%% Initial setting and loading necessary datasets

stnNo = 6; % (1-6) No of one of HRSs listed in 'DS_HRS.mat'
Thr = 0.01; %  % top 1% threshold

load(['Output\',num2str(stnNo),'.mat']) % 'valResults'
load('Output\Scores.mat') % 'Scr'

%% Calculating scores

R = Scr.pr(:,4); % R b/w obs and sim for validation period

hits = Scr.sc(:,1); % hits
fa = Scr.sc(:,2); % false alarms
misses = Scr.sc(:,3); % misses
cr = Scr.sc(:,4); % correct rejections

PC = (hits+cr)./(hits+fa+misses+cr);
TS = hits./(hits+fa+misses);
FOH = hits./(hits+fa);
POD = hits./(hits+misses);
PSS = POD - fa./(fa+cr);

scores_all = [R,PC,TS,FOH,POD,PSS,hits,fa,misses,cr];
scores_all = scores_all(stnNo, :);

%% Determining thresholds

dateNum = valResults{1, 9}(:,1);
obs = valResults{1, 9}(:,2);
sim = valResults{1, 9}(:,3);

[fo,xo] = ecdf(obs); % for observation
[~,tempIdx] = min(abs((1-Thr) - fo));
thrObs = xo(tempIdx,1);

[fs,xs] = ecdf(sim); % for simulation
[~,tempIdx] = min(abs((1-Thr) - fs));
thrSim = xs(tempIdx,1);

%% Plotting CDFs of observation and simulation

figure('units','normalized','outerposition',[0 0 1 1])

o1 = plot(xo,fo,'r-','Linewidth',1); % observation
hold on
plot([0, thrObs],[1-Thr,1-Thr],'k--','Linewidth',0.5);
o2 =  plot([thrObs, thrObs], [0, 1-Thr],'r--','Linewidth',0.5);

s1 = plot(xs,fs,'b-','Linewidth',1); % simulation
plot([0, thrSim],[1-Thr,1-Thr],'k--','Linewidth',0.5);
s2 =  plot([thrSim, thrSim], [0, 1-Thr],'b--','Linewidth',0.5);
hold off

ylabel('CDFs of Obs/Sim');
xlabel(['Q^{obs/sim}', ' (','m^3','/','day',')']);

hlego = legend([o1,o2,s1,s2],...    
    'Observation',...
    'Threshold for Obs (top 1% CDF)',...    
    'Simulation',...
    'Threshold for Sim (top 1% CDF)',...    
    'Location','best',...
    'Orientation','vertical');

set(hlego,'Interpreter','none')

set(findall(gcf,'-property','FontSize'),'FontSize',12)
saveas(gcf,['Output\CDF_',valResults{1, 1}],'tif');

%% Plotting time series of observation and simulation

close all

Dates = [19910101;19960101;20010101;20060101;20110101;20160101];
xData = NaN(size(Dates,1),1); % date number 
for i = 1:size(Dates,1)
    xData(i,1) = datenum(num2str(Dates(i,1)),'yyyymmdd');
    
end
xLimit = [xData(1,1) xData(end,1)];% Range

f = figure('units','normalized','outerposition',[0 0 1 1]);

colNames = {'R','PC','TS','FOH','POD','PSS'}; % inserting a score table on the figure
t = uitable(f,'Data',round(scores_all(1,1:6),4), ...
    'ColumnName',colNames,'RowName',{'Scores'});
set(t,'units','normalized')
set(t,'position',[0.595 0.925 0.31 0.075])
                 % [left bottom width height]

subplot(2,1,1) % Observation
o1 = plot(dateNum,obs,'r-','Linewidth',0.5);
hold on
o2 = plot(dateNum,repmat(thrObs,size(dateNum,1),1),'k--','Linewidth',1);
hold off
ylabel(['Q^{obs}', ' (','m^3','/','day',')']);
set(gca,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)
hlego = legend([o1,o2],...
    'Observed Q',...
    'Threshold (top 1%)',...
    'Location','northwest',...
    'Orientation','horizontal');

set(hlego,'Interpreter','none')

xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'yyyy'));

subplot(2,1,2)% Simulation
s1 = plot(dateNum,sim,'b-','Linewidth',0.5);
hold on
s2 = plot(dateNum,repmat(thrSim,size(dateNum,1),1),'k--','Linewidth',1);
hold off
ylabel(['Q^{sim}', ' (','m^3','/','day',')']);
hs = gca;
set(hs,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)
hlego = legend([s1,s2],...
    'Simulated Q',...
    'Threshold (top 1%)',...
    'Location','northwest',...
    'Orientation','horizontal');

set(hlego,'Interpreter','none')

xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'yyyy'));

set(findall(gcf,'-property','FontSize'),'FontSize',12)

saveas(gcf,['Output\TS_',valResults{1, 1}],'tif');