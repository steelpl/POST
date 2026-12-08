function [SM, Rain] = post_synthetic_forcing(nCell, nT, seed)
%POST_SYNTHETIC_FORCING Synthetic daily rainfall and soil moisture for the example.
%
%   [SM, Rain] = post_synthetic_forcing(nCell, nT, seed)
%
%   Rain  nCell x nT (mm/day): seasonal wet-day probability, a common
%         catchment-wide storm signal and cell-to-cell variation;
%         exponential depths with occasional large storms.
%   SM    nCell x nT (m^3/m^3): a leaky bucket driven by the rainfall,
%         with retrieval noise and about 10% missing days, as in
%         satellite soil moisture products.
%   Base MATLAB only (no Statistics Toolbox).

if nargin >= 3 && ~isempty(seed)
    if exist('OCTAVE_VERSION', 'builtin')
        rand('state', seed); randn('state', seed); %#ok<RAND>
    else
        rng(seed, 'twister');
    end
end

t = 1:nT;
pWet = 0.30 + 0.15 * sin(2 * pi * t / 365.25);          % seasonal wet-day probability
wetDay = rand(1, nT) < pWet;                              % catchment-wide rain days
depth = -log(rand(1, nT)) * 8;                            % mean 8 mm on wet days
storm = rand(1, nT) < 0.03;                               % about 11 storms per year
depth(storm) = depth(storm) * 5;

cellFactor = 0.7 + 0.6 * rand(nCell, 1);                  % fixed spatial pattern
localWet = rand(nCell, nT) < 0.85;                        % patchy rain
Rain = (cellFactor * (depth .* wetDay)) .* localWet .* (0.8 + 0.4 * rand(nCell, nT));

% leaky bucket soil moisture
k = 8 + 4 * rand(nCell, 1);                               % drying time scale (days)
decay = exp(-1 ./ k);
SM = zeros(nCell, nT);
s = 0.15 + 0.1 * rand(nCell, 1);
for i = 1:nT
    s = 0.05 + (s - 0.05) .* decay + 0.004 * Rain(:, i);
    s = min(s, 0.45);
    SM(:, i) = s;
end
SM = SM + 0.01 * randn(nCell, nT);
SM(rand(nCell, nT) < 0.10) = NaN;                         % retrieval gaps
end
