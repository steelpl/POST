%% Verbatim copy of the local function fun_cost in the original fun_opt_para.m
%% (POST v1.0, 2017), renamed and with sumQ_all added as a second output.
%% Used only by tests/run_tests.m as the reference implementation.
function [objFunc, sumQ_all] = legacy_fun_cost(pars,row,col,Q,flowLth,Slope,DEM,nodeIdx,...
    uIdx,CN,SM,Rain,meanS)

Alpha = pars(1); Beta = pars(2); p = pars(3); % three parameters to be optimised

A = 0.8; B = 0.7; C = 0.5; % parameters for TL calculation
UArea = deg2km(0.05)^2; % unit area in km^2

maxSM = nanmax(SM,[],2); minSM = nanmin(SM,[],2); % max & min SM at each grid

dailyQs_all = zeros(p*size(SM,2),1); %Pre-allocation
for i = 1:size(SM,2)
    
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
            Rain_temp = Rain(:,tempIdx);
            DOS_temp = SM(:,tempIdx);
            DOS_temp = (DOS_temp - minSM)./(maxSM - minSM); % degree of saturation
            
        elseif tempIdx < 1
            Rain_temp = NaN(size(Rain_period,1),1);
            DOS_temp = NaN(size(Rain_period,1), 1);
            
        end

        Rain_period(:,day_idx) = Rain_temp;
        
        S2 = (25400./CN) - 254; % S for AMC(II)        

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
                for node_nr = 1:size(nodeIdx,1)
                    
                    node_giver = nodeIdx(node_nr,1);
                    node_reicever = nodeIdx(node_nr,2);
                    
                    % Eq.2
                    flow_lth = flowLth(node_giver == uIdx) -...
                        flowLth(node_reicever == uIdx); % flow length
                    S_avg = 0.5*(tempS(node_giver == uIdx) + tempS(node_reicever == uIdx)); % average S in mm
                    Y = Slope(node_giver == uIdx)*100; % local slope in percent from giver to receiver
                    
                    if Y < meanS
                        Y = meanS; % for preventing infinite TL
                        
                    end
                    
                    TL = power(flow_lth, A)*power(S_avg, B)/(Beta*power(Y, C));
                    
                    network_prop = [network_prop; node_giver,node_reicever,TL];
                    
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
                theNode = sub2ind(size(DEM),row,col);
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
sumQ_all =  zeros(size(SM,2),1); %Pre-allocation
for i = 1:size(SM,2)
    
    start_idx = p*i - (p-1);
    end_idx = start_idx + (p-1);
    
    segmentq = dailyQs_all(start_idx:end_idx,1);
    
    weight_all = [];
    for j = 1:size(segmentq,1)        
        weight_all = [weight_all; exp(-(size(segmentq,1)- j)/(p-1))];
        
    end
    
    data_all = [weight_all.*segmentq,weight_all]; % weighted Q, weight
    sumq = sum(data_all(:,1))/sum(data_all(:,2));
    sumQ_all(i,1) = sumq;
    
end

% Calculating R to be maximized
obs = Q(p+1:end,1);
sim = sumQ_all(p+1:end,1);

R = corr(obs, sim, 'type','Pearson','rows','pairwise');
objFunc = - R;

end