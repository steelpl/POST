function C = prep_catchment(topo, row, col)
%PREP_CATCHMENT Extract the upstream flow tree and static attributes of a station.
%
%   C = prep_catchment(topo, row, col)
%
%   topo     struct from prep_topography (or any struct with fields
%            siz, ix, ixc, flowDist, slope, elev, CN, cellDeg)
%   row,col  DEM cell of the station
%
%   Returns the catchment cells (C.uIdx, sorted global indices), the flow
%   edges in local indices (C.giver -> C.recv), edge lengths and slopes, the
%   catchment mean slope, S for AMC(II) and the edges grouped by distance
%   (in edges) from the outlet (C.levels).

outletG = sub2ind(topo.siz, row, col);
E = post_upstream_edges(topo.ix, topo.ixc, outletG);
if isempty(E)
    E = [outletG, outletG]; % single-cell catchment (original convention)
end

uIdx = unique(E(:));
[~, g] = ismember(E(:, 1), uIdx);
[~, r] = ismember(E(:, 2), uIdx);
keep = g ~= r; % drop the self-loop of a single-cell catchment

C.row = row; C.col = col;
C.edgesGlobal = E;
C.uIdx = uIdx;
C.outlet = find(uIdx == outletG);
C.giver = g(keep);
C.recv = r(keep);
C.cellDeg = topo.cellDeg;

C.flowDist = double(topo.flowDist(uIdx));   % km from the DEM outlet
C.slope    = double(topo.slope(uIdx));      % local slope (m/m)
C.elev     = double(topo.elev(uIdx));       % m
C.CN       = double(topo.CN(uIdx));
C.S2       = (25400 ./ C.CN) - 254;         % potential retention, AMC(II), mm

% mean slope (%) between the most remote cell and the outlet
tmp = sortrows([C.flowDist, C.elev / 1000], -1);
deltaFlth = abs(tmp(1, 1) - tmp(end, 1));
deltaEle  = abs(tmp(1, 2) - tmp(end, 2));
C.meanSlope = deltaEle / deltaFlth * 100;

% edge attributes
C.flowLen = C.flowDist(C.giver) - C.flowDist(C.recv);
Y = C.slope(C.giver) * 100;          % local slope in percent
Y(Y < C.meanSlope) = C.meanSlope;    % floor, prevents infinite travel time
C.Ypct = Y;

% group edges by the depth of their giver (edges to the outlet = level 1)
nCell = numel(uIdx);
depth = NaN(nCell, 1);
depth(C.outlet) = 0;
levels = {};
d = 0;
while true
    e = find(depth(C.recv) == d & isnan(depth(C.giver)));
    if isempty(e); break; end
    d = d + 1;
    depth(C.giver(e)) = d;
    levels{d} = e(:).'; %#ok<AGROW>
end
if any(isnan(depth))
    error('prep_catchment:tree', 'Some catchment cells do not drain to the outlet.');
end
C.depth = depth;
C.levels = levels;

end
