function [abcd, thrObs, thrSim] = post_contingency(obs, sim, Thr, nanMode)
%POST_CONTINGENCY 2 x 2 contingency table for exceedance of the top Thr.
%
%   [abcd, thrObs, thrSim] = post_contingency(obs, sim, Thr, nanMode)
%
%   Thr      exceedance fraction (0.01 = top 1%)
%   nanMode  'legacy' (default): thresholds from non-NaN values, but every
%            day is classified, so a day with missing obs counts as "no
%            event" (false alarm or correct rejection), as in the released
%            code. 'exclude': only days with both obs and sim are used.
%
%   abcd     [hits, false alarms, misses, correct rejections]; NaN if a
%            threshold cannot be computed.

if nargin < 4 || isempty(nanMode); nanMode = 'legacy'; end
obs = double(obs(:)); sim = double(sim(:));

if strcmpi(nanMode, 'exclude')
    ok = ~isnan(obs) & ~isnan(sim);
    obs = obs(ok); sim = sim(ok);
end

thrObs = post_ecdf_threshold(obs, 1 - Thr);
thrSim = post_ecdf_threshold(sim, 1 - Thr);
if isnan(thrObs) || isnan(thrSim)
    abcd = NaN(1, 4); return
end

s = sim > thrSim;
o = obs > thrObs;
abcd = [sum(s & o), sum(s & ~o), sum(~s & o), sum(~s & ~o)];
end
