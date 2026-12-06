function [sumQ, D] = post_simulate(pars, Mdl, areaScaling)
%POST_SIMULATE Simulate the daily flood signal with the three POST modules.
%
%   [sumQ, D] = post_simulate(pars, Mdl, areaScaling)
%
%   pars        [alpha, beta, p]
%   Mdl         model struct from post_build_model
%   areaScaling 'legacy' (default) reproduces the released code, which
%               multiplies the runoff sum of an isochrone band by the number
%               of cells in that band. 'volume' uses the plain volume
%               (sum of runoff depth x cell area). See README.
%
%   sumQ        nT x 1 simulated flow (m^3/day)
%   D           nT x p contributions; column j is the flow arriving on day i
%               from runoff generated on day i-(p-j) (same layout as the
%               p-day segments of the original code)
%
%   Module 1 (generation): soil moisture accounting runoff (Michel et al., 2005)
%   Module 2 (transfer):   travel time to the outlet along the D8 tree,
%                          TL = L^0.8 S^0.7 / (beta Y^0.5) per edge
%   Module 3 (accumulation): exponentially weighted mean over p lags
%
%   Equivalent to the original fun_cost/fun_sim_valPeriod loops. The
%   original rebuilt a digraph and an all-pairs distance matrix for every
%   day and lag; here travel times are accumulated once per lag along the
%   flow tree for all days at once (cost O(p*nT*nEdges)).

if nargin < 3 || isempty(areaScaling); areaScaling = 'legacy'; end
legacyArea = strcmpi(areaScaling, 'legacy');

alpha = pars(1); beta = pars(2); p = round(pars(3));
B = 0.7; % exponent of S in TL (A = 0.8 and C = 0.5 are folded into Kfl, KY)

nT = Mdl.nT; nCell = Mdl.nCell;
g = Mdl.giver; r = Mdl.recv;

% ---- Module 1: generation (all days at once, time x cell) ----------------
S2 = Mdl.S2;                       % 1 x nCell, S for AMC(II)
V0 = Mdl.DOS .* S2;                % initial storage level
Sa = S2 * alpha;
Room = S2 + Sa - V0;
Qg = scs_runoff(Mdl.Rain, V0, Sa, S2);
Qg(isnan(Qg)) = 0;                 % original used nansum on runoff

validRoom = ~isnan(Room);
Room0 = Room; Room0(~validRoom) = 0;
Ssum = zeros(nT, nCell);
Scnt = zeros(nT, nCell);

% ---- Module 2: transfer, one pass per lag L = 0..p-1 ---------------------
D = zeros(nT, p);
for L = 0:p-1
    if L >= nT; break; end
    % mean storage room over days i-L..i (NaN-ignoring, like nanmean)
    Ssum(L+1:end, :) = Ssum(L+1:end, :) + Room0(1:nT-L, :);
    Scnt(L+1:end, :) = Scnt(L+1:end, :) + validRoom(1:nT-L, :);
    Sw = Ssum ./ Scnt;

    % edge travel times (hours) and accumulated time to the outlet
    Savg = 0.5 * (Sw(:, g) + Sw(:, r));
    TL = (Mdl.Kfl .* Savg.^B) ./ (beta * Mdl.KY);
    Tt = zeros(nT, nCell);
    for d = 1:numel(Mdl.levels)
        e = Mdl.levels{d};
        Tt(:, g(e)) = TL(:, e) + Tt(:, r(e));
    end

    % cells inside the isochrone band [24L, 24(L+1)) hours
    M = (Tt >= 24*L) & (Tt < 24*(L+1));

    Qlag = zeros(nT, nCell);
    Qlag(L+1:end, :) = Qg(1:nT-L, :);
    s = sum(Qlag .* M, 2);
    if legacyArea
        s = sum(M, 2) .* Mdl.UArea * 1000 .* s;
    else
        s = Mdl.UArea * 1000 .* s;
    end
    D(:, p - L) = s;
end

% ---- Module 3: accumulation ----------------------------------------------
j = 1:p;
if p > 1
    w = exp(-(p - j) / (p - 1));
else
    w = 1; % original gave 0/0 = NaN for p = 1
end
sumQ = sum(D .* w, 2) / sum(w);

end

function Q = scs_runoff(P, V0, Sa, S2)
% Soil moisture accounting runoff, three cases of Michel et al. (2005)
nT = size(P, 1);
SaM = repmat(Sa, nT, 1);
S2M = repmat(S2, nT, 1);
Q = zeros(size(P));

X = P + V0 - SaM;
c2 = V0 > SaM - P & V0 < SaM;                         % case 2
Q(c2) = (X(c2).^2) ./ (X(c2) + S2M(c2));

Y = S2M + SaM - V0;
c3 = V0 >= SaM & V0 <= SaM + S2M;                     % case 3
Q(c3) = P(c3) .* (1 - (Y(c3).^2) ./ (S2M(c3).^2 + Y(c3) .* P(c3)));
end
