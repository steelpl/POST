%% Verbatim copy of the Tc / maxDays block of the original fun_opt_para.m (POST v1.0).
%% Used only by tests/run_tests.m.
function [maxDays, Dist_sel] = legacy_max_days(allNode_up, flowDist, uIdx, S2, localSlope, meanSlope, dem, row_dem, col_dem)
% Calcuating Tc by the original NRCS-CN watershed lag method
network_prop = [];
for node_nr = 1:size(allNode_up,1)
    
    node_giver = allNode_up(node_nr,1);
    node_reicever = allNode_up(node_nr,2);    
    
    flow_lth = flowDist(node_giver == uIdx) -...
        flowDist(node_reicever == uIdx); % actual flow length
    S_avg = 0.5*(S2(node_giver == uIdx) + S2(node_reicever == uIdx))/25.4; % average S in inch
    Y = localSlope(node_giver == uIdx)*100; % local slope in percent from giver to receiver
    
    if Y < meanSlope
        Y = meanSlope; % for preventing infinite Tc
        
    end
    
    tc = power(distdim(flow_lth, 'km', 'ft'),0.8)*... % NRCS-CN watershed lag method
        power(S_avg+1,0.7)/(1140*power(Y,0.5));
            
    network_prop = [network_prop; node_giver,node_reicever,tc];
    % (1) giver node, (2) reciever node, (3) tc
    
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
% plot(temp_graph)
Dist = distances(temp_graph); % distance node to node
theNode = sub2ind(size(dem),row_dem,col_dem);
Dist_sel = Dist(:,theNode == node_names);
Dist_sel = sortrows(Dist_sel);

meanDays = round(max(Dist_sel)*2/24);
maxDays = meanDays; 
maxDays(maxDays>30) = 30; 

end
