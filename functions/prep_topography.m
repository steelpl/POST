function topo = prep_topography(cfg)
%PREP_TOPOGRAPHY Flow network and gridded attributes shared by all stations.
%
%   topo = prep_topography(cfg)
%
%   Computed once (the original recomputed FLOWobj, flow distance and
%   gradient for every station, twice per station in calibration).
%   Requires TopoToolbox (Schwanghart and Scherler, 2014).

if exist('GRIDobj', 'file') ~= 2 && exist('GRIDobj', 'class') ~= 8
    error('prep_topography:TopoToolbox', ...
        'TopoToolbox is not on the MATLAB path (https://topotoolbox.wordpress.com/).');
end

dem = GRIDobj(cfg.demFile);
FD = FLOWobj(dem);

fd = flowdistance(FD);              % distance from the DEM outlets (deg)
fd.Z = post_deg2km(fd.Z);           % km (same arithmetic as the original)

G = FLOWobj2gradient(FD, dem);      % dz (m) per deg
G = G / post_deg2km(1) / 1000;      % m/m

cn = GRIDobj(cfg.cnFile);
if ~isequal(cn.size, dem.size)
    error('prep_topography:grid', 'Curve Number grid does not match the DEM grid.');
end

topo.siz = dem.size;
topo.cellDeg = dem.cellsize;
topo.ix = double(FD.ix);
topo.ixc = double(FD.ixc);
topo.flowDist = double(fd.Z(:));
topo.slope = double(G.Z(:));
topo.elev = double(dem.Z(:));
topo.CN = double(cn.Z(:));

end
