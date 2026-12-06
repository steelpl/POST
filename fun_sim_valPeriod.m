%% ========================================================================
%%   This Matlab script is a dependent function on 'step2_sim_valPeriod.m'
%% 
%%   It calls the following functions:
%%   genDateList.m
%%   upSlopeIdx.m
%%   m2v.m
%%   TopoToolbox (https://topotoolbox.wordpress.com/)
%%      - Schwanghart, W., & Scherler, D. (2014). Short Communication: TopoToolbox 2-MATLAB-based 
%%        software for topographic analysis and modeling in Earth surface sciences. Earth Surface Dynamics, 2(1), 1. 
%% 
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================
function fun_sim_valPeriod(DS,pars)

% generating date list
date_list_whole = genDateList(1991, 2015); % from-year, to-year
startInd = find(19910101 == date_list_whole(:,1)); % start date of period in 'yyyymmdd'
endInd = find(20151231 == date_list_whole(:,1)); % end date of period in 'yyyymmdd'
date_list_period = date_list_whole(startInd:endInd,:);
% (1) yyyymmdd, (2) day of year, (3) yyyy, (4) mdd, (5) dd, (6) yyyymm

dateNum = NaN(size(date_list_period,1),1); % date number generation
for i = 1:size(date_list_period,1)
    dateString = [num2str(date_list_period(i,1)), '090000']; % AWAP precipitation D-1 9AM - D 9AM
    dateNum(i,1) = datenum(dateString,'yyyymmddHHMMSS');
    
end

% Station information
Stn_nr = DS{1, 1}; stn_name = DS{1, 2}; 
row_dem = DS{1, 6}; col_dem = DS{1, 7};

disp([stn_name,' in progress']);

% Loading HRS discharge data (http://www.bom.gov.au/waterdata/)
% File names were changed to 'station ID.csv' but format was maintained
fileHRS = ['Input\HRS_all\',Stn_nr,'.csv'];
fID = fopen(fileHRS,'r');
rawData = textscan(fID, '%s %f %u %u', 'HeaderLines',10,'Delimiter', ',');
fclose(fID);

yyyymmdd = char(rawData{1, 1});
yyyymmdd = [yyyymmdd(:,1:10), yyyymmdd(:,12:19)];
Stn_datenum_all = datenum(yyyymmdd,'yyyy-mm-ddHH:MM:SS');

flowrate_raw = rawData{1, 2}; % loading raw discharge data

flowrate_daily = NaN(size(dateNum,1),2); % converting to daily discharge data
for  ii = 1:size(dateNum,1)
    
    tempDN = dateNum(ii,1);
    temp_diff = tempDN - Stn_datenum_all;    
    
    flowrate_daily(ii,1:2) =...
        [tempDN,nanmean(flowrate_raw(temp_diff>= 0 & temp_diff<= 1,:))];
    
end

Q = flowrate_daily(:,2); Q = double(Q);
Q = Q*3600*24; % m^3/sec => m^3/day

% Calculating topographic attributes by using 'TopoToolBox' (Schwanghart et al. (2014))
dem = GRIDobj('Input\MD_005.tif');

allNode_up = upSlopeIdx(dem, row_dem,col_dem); % all grid indices within the actchment

if isempty(allNode_up) == 1 % => only include the station-located grid cell
    allNode_up = [sub2ind(size(dem.Z),row_dem,col_dem),...
        sub2ind(size(dem.Z),row_dem,col_dem)];
    
end

FD = FLOWobj(dem); % flow direction

flowlth = flowdistance(FD); % flow distance from the outlet to each grid cell
flowlth.Z= deg2km(flowlth.Z);
flowlth = flowlth.Z(:);
flowlth = double(flowlth);
[uIdx,flowlth] = m2v(allNode_up, flowlth); % mv2: matrix to vectors

localSlope = FLOWobj2gradient(FD,dem); %flow gradient
localSlope = localSlope/deg2km(1)/1000; % convert from degree to meter
localSlope = localSlope.Z(:);
localSlope = double(localSlope);
[~,localSlope] = m2v(allNode_up, localSlope);

dem = double(dem.Z);

[~,elevations] = m2v(allNode_up, dem); 

tempDS = [flowlth, elevations/1000];
tempDS = sortrows(tempDS,-1);

deltaFlth = abs(tempDS(1,1)-tempDS(end,1));
deltaEle = abs(tempDS(1,2)-tempDS(end,2));

meanS = deltaEle/deltaFlth;
meanS = meanS*100; % mean slope in percent

% Load SM data
fullPath = 'Input\SM_CCI_val_25.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['SM_all = ',var_name,';']); eval(['clear ',var_name,';']);
[~, SM_all] = m2v(allNode_up, SM_all);

% Load rainfall data
fullPath = 'Input\P_AWAP_val_25.mat'; % 'RAIN_all'
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['Rain_all = ',var_name,';']); eval(['clear ',var_name,';']);
[~, Rain_all] = m2v(allNode_up, Rain_all);

% Load CN
CN2 = GRIDobj('Input\HWSD_CN_MD.tif');
CN2 = CN2.Z;
[~,CN2] = m2v(allNode_up, CN2);

% Setting parameters
Alpha = pars(2); Beta = pars(3); p = pars(4); % optimised three parameters

A = 0.8; B = 0.7; C = 0.5; % parameters for TL calculation
UArea = deg2km(0.05)^2; % unit area in km^2

maxSM = nanmax(SM_all,[],2); minSM = nanmin(SM_all,[],2); % max & min SM at each grid

dailyQs_all = zeros(p*size(SM_all,2),1); %Pre-allocation
for i = 1:size(SM_all,2)
    
    idx_today = i;
    
    start_idx = p*idx_today - (p-1);
    end_idx = start_idx + (p-1);
    
    % To read variables within noDays from past to present
    Rain_period = NaN(size(uIdx,1),p);
    Room_period = NaN(size(uIdx,1),p);
    V0_period = NaN(size(uIdx,1),p);
    Q_period = NaN(size(uIdx,1),p);
    for day_idx = 1:p
        
        % Past p days
        tempIdx = idx_today-(p-day_idx);
        
        if tempIdx >= 1
            Rain_temp = Rain_all(:,tempIdx);
            DOS_temp = SM_all(:,tempIdx);
            DOS_temp = (DOS_temp - minSM)./(maxSM - minSM); % degree of saturation
            
        elseif tempIdx < 1
            Rain_temp = NaN(size(Rain_period,1),1);
            DOS_temp = NaN(size(Rain_period,1), 1);
            
        end

        Rain_period(:,day_idx) = Rain_temp;
        
        S2 = (25400./CN2) - 254; % S for AMC(II)        

        V0 = DOS_temp; V0 = V0.*S2;% Initial storage level
        V0_period(:,day_idx) = V0;      
        
        Sa = S2*Alpha;
        
        Room = S2 + Sa - V0;
        Room_period(:,day_idx) = Room;
        
        tempV0 = V0_period(:,day_idx);
        
        % Module1(generation): Estimating Q by Soil Moisture Accounting (Michel et al. (2005))
        Q_temp = zeros(size(uIdx,1),1); %Pre-allocation          
                
        Q_temp(tempV0 <= Sa - Rain_temp) = 0; % Case 1
                
        tempIdx = find(tempV0 > Sa - Rain_temp & tempV0 < Sa); % Case 2
        Q_temp(tempIdx) = ...
            ((Rain_temp(tempIdx)+tempV0(tempIdx)-Sa(tempIdx)).^2)./...
            (Rain_temp(tempIdx)+tempV0(tempIdx)-Sa(tempIdx)+S2(tempIdx));
        
        tempIdx = find(tempV0 >= Sa & tempV0 <= Sa + S2); % Case 3
        Q_temp(tempIdx) = ...
            Rain_temp(tempIdx).*(1-((S2(tempIdx)+Sa(tempIdx)-tempV0(tempIdx)).^2)./...
            (S2(tempIdx).^2+(S2(tempIdx)+Sa(tempIdx)-tempV0(tempIdx)).*Rain_temp(tempIdx)));
        
        Q_period(:,day_idx) = Q_temp;
        
    end
    
    % Module2(transfer): calculating TL by Eq.2
    Q_mean = nanmean(Q_period,2);
    criteriaQ = nansum(Q_mean(:));        
    
    dailyQs = zeros(p,1); % Pre-allocation
    if criteriaQ > 0        
        
        for day_idx = 1:p
            
            deltaT = p - day_idx;
            
            tempS = Room_period(:,day_idx:end);
            tempS = nanmean(tempS,2);
            
            tempQ = Q_period(:,day_idx);

            tempS = tempS(:); tempQ = tempQ(:);
            if nansum(tempQ) > 0 % checking feasibility                
                
                % Calculating network properties
                network_prop = [];
                for node_nr = 1:size(allNode_up,1)
                    
                    node_giver = allNode_up(node_nr,1);
                    node_reicever = allNode_up(node_nr,2);
                    
                    % Eq.2
                    flow_lth = flowlth(node_giver==uIdx) -...
                        flowlth(node_reicever==uIdx); % flow length
                    S_avg = 0.5*(tempS(node_giver==uIdx)+tempS(node_reicever==uIdx)); % average S in mm
                    Y = localSlope(node_giver==uIdx)*100; % local slope in percent from giver to receiver
                    
                    if Y < meanS
                        Y = meanS;  % for preventing infinite TL
                        
                    end
                    
                    tc = power(flow_lth,A)*...
                        power(S_avg,B)/(Beta*power(Y,C));
                    
                    network_prop = [network_prop; node_giver,node_reicever,tc];
                    
                end
                
                node_names = unique(network_prop(:,1:2));
                node_names = node_names(:);
                
                temp_graph = digraph(network_prop(:,1),...
                    network_prop(:,2), network_prop(:,3)); % giver, reciever, time(weight)
                
                all_dum_nodes = 1:max(node_names);
                all_dum_nodes = all_dum_nodes(:);
                node_toberm = all_dum_nodes;
                idx_rm = ismember(node_toberm,node_names);
                node_toberm(idx_rm) = [];
                
                temp_graph = rmnode(temp_graph, node_toberm);
                Dist = distances(temp_graph); % distance node to node
                theNode = sub2ind(size(dem),row_dem,col_dem);
                effNodes = node_names((24*(deltaT+1) > Dist(:,theNode == node_names) &...
                    24*deltaT <= Dist(:,theNode == node_names)),1); % nodes within isochrones
                % IMPORTANT - should be column designation for upstream detection
                 
                if ~isempty(effNodes) == 1
                    tempdailyQs = nansum(tempQ(ismember(uIdx,effNodes)));
                    tempdailyQs = size(effNodes(:),1)*UArea*1000*tempdailyQs; % Unit conversion to cms                    
                    
                    dailyQs(day_idx,1) = tempdailyQs;
                end
                
            end
        end
        
        if nansum(dailyQs) ~= 0
            dailyQs_all(start_idx:end_idx,1) = dailyQs;
            
        end
        
    end    
end

%  Module3(accumulation): Sum all Qs in every p-day segment
sumQ_all =  zeros(size(SM_all,2),1); %Pre-allocation
for i = 1:size(SM_all,2)
    
    start_idx = p*i - (p-1);
    end_idx = start_idx + (p-1);
    
    segmentq = dailyQs_all(start_idx:end_idx,1);
    
    weight_all = [];
    for j = 1:size(segmentq,1)
        weight_all = [weight_all; exp(-(size(segmentq,1) - j)/(p-1))];
        
    end
    
    data_all = [weight_all.*segmentq,weight_all]; % weighted Q, weight
    sumq = sum(data_all(:,1))/sum(data_all(:,2));
    
    sumQ_all(i,1) = sumq;    
end

% Calculating R
obs = Q;
sim = sumQ_all;

R = corr(obs, sim, 'type','Pearson','rows','pairwise');

TS_all = [dateNum,obs,sim,nanmean(Rain_all,1)'];

valResults = {};
valResults = [DS(1,1:8),TS_all, Alpha, Beta, p, R];

save_filename = ['Output\',num2str(pars(1,1)),'.mat'];
save(save_filename,'valResults','-v7.3');

end