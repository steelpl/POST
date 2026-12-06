%% Daily averaging loop of the original fun_sim_valPeriod.m (POST v1.0).
%% Used only by tests/run_tests.m.
function flowrate_daily = legacy_daily_flow(dateNum, Stn_datenum_all, flowrate_raw)
flowrate_daily = NaN(size(dateNum,1),2); % converting to daily discharge data
for  ii = 1:size(dateNum,1)
    
    tempDN = dateNum(ii,1);
    temp_diff = tempDN - Stn_datenum_all;    
    
    flowrate_daily(ii,1:2) =...
        [tempDN,nanmean(flowrate_raw(temp_diff>= 0 & temp_diff<= 1,:))];
    
end

end
