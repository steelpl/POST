function valResults = fun_sim_valPeriod(Mdl, pars, Q, dateNum, stnInfo, outFile, cfg)
%FUN_SIM_VALPERIOD Simulate the validation period of one station and save it.
%
%   valResults = fun_sim_valPeriod(Mdl, pars, Q, dateNum, stnInfo, outFile, cfg)
%
%   Mdl      model struct from post_build_model (validation period)
%   pars     [alpha, beta, p]
%   Q        nT x 1 observed flow (m^3/day)
%   dateNum  nT x 1 datenums
%   stnInfo  1 x 8 cell, columns 1-8 of the station table (DS)
%   outFile  MAT-file to write (variable 'valResults'); skipped if empty
%
%   valResults has the same layout as the original:
%   {stnInfo{1:8}, [dateNum, obs, sim, catchment-mean rain], alpha, beta, p, R}
%   R is computed over all days, as in the original.

Q = double(Q(:));
sim = post_simulate(pars, Mdl, cfg.areaScaling);
R = post_corr(Q, sim);

rain = Mdl.Rain;
nValid = sum(~isnan(rain), 2);
rain(isnan(rain)) = 0;
meanRain = sum(rain, 2) ./ nValid;

TS_all = [dateNum(:), Q, sim, meanRain];
valResults = [stnInfo(1, 1:8), {TS_all}, {pars(1)}, {pars(2)}, {pars(3)}, {R}];

if ~isempty(outFile)
    save_valResults(outFile, valResults);
end
end

function save_valResults(outFile, valResults) %#ok<INUSD>
save(outFile, 'valResults', '-v7.3');
end
