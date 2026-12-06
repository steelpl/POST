function [maxDays, Tt] = post_max_travel_days(C, maxLag)
%POST_MAX_TRAVEL_DAYS Upper bound of p from the NRCS-CN watershed lag method.
%
%   [maxDays, Tt] = post_max_travel_days(C, maxLag)
%
%   Travel time (hours) from each cell to the outlet with the NRCS lag
%   formula, tc = L_ft^0.8 (S_in + 1)^0.7 / (1140 Y^0.5), using S for
%   AMC(II). maxDays = round(2 * max(Tt) / 24), limited to [1, maxLag]
%   (maxLag default 30). The original code had no lower limit, so a
%   catchment with max(Tt) < 6 h gave an upper bound of 0 and ga failed.

if nargin < 2 || isempty(maxLag); maxLag = 30; end

km2ft = 1000 / 0.3048;            % same factor as distdim(...,'km','ft')
g = C.giver; r = C.recv;
S_avg = 0.5 * (C.S2(g) + C.S2(r)) / 25.4;   % mean S in inch
tc = power(C.flowLen * km2ft, 0.8) .* power(S_avg + 1, 0.7) ./ (1140 * power(C.Ypct, 0.5));

Tt = zeros(numel(C.uIdx), 1);
for d = 1:numel(C.levels)
    e = C.levels{d};
    Tt(g(e)) = tc(e) + Tt(r(e));
end

meanDays = round(max(Tt) * 2 / 24);
maxDays = min(max(meanDays, 1), maxLag);

end
