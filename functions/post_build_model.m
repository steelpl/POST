function Mdl = post_build_model(C, SM, Rain, maxLag)
%POST_BUILD_MODEL Precompute parameter-independent model inputs.
%
%   Mdl = post_build_model(C, SM, Rain)
%
%   C     catchment struct from prep_catchment
%   SM    nCell x nT soil moisture, rows in C.uIdx order
%   Rain  nCell x nT rainfall (mm/day), rows in C.uIdx order
%   maxLag upper limit of p in days (default 30)
%
%   Arrays are stored as time x cell so that the per-cell column operations
%   in post_simulate use contiguous memory.

if nargin < 4 || isempty(maxLag); maxLag = 30; end
nCell = numel(C.uIdx);
if size(SM, 1) ~= nCell || size(Rain, 1) ~= nCell
    error('post_build_model:size', 'SM and Rain must have one row per catchment cell.');
end
if size(SM, 2) ~= size(Rain, 2)
    error('post_build_model:size', 'SM and Rain must have the same number of days.');
end

SM = double(SM);
maxSM = max(SM, [], 2);   % max/min ignore NaN, as nanmax/nanmin did
minSM = min(SM, [], 2);
DOS = (SM - minSM) ./ (maxSM - minSM);   % degree of saturation

Mdl.DOS   = DOS.';
Mdl.Rain  = double(Rain).';
Mdl.S2    = C.S2(:).';
Mdl.Kfl   = (C.flowLen(:).^0.8).';      % flow length^A, A = 0.8
Mdl.KY    = (C.Ypct(:).^0.5).';         % slope^C,      C = 0.5
Mdl.giver = C.giver(:).';
Mdl.recv  = C.recv(:).';
Mdl.levels = C.levels;
Mdl.outlet = C.outlet;
Mdl.nT    = size(SM, 2);
Mdl.nCell = nCell;
Mdl.UArea = post_deg2km(C.cellDeg)^2;   % cell area (km^2), as in the original
Mdl.maxDays = post_max_travel_days(C, maxLag);  % upper bound for p

end
