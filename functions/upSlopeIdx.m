function nodeIdx_up = upSlopeIdx(DEMorFD, row, col)
%UPSLOPEIDX Flow edges upstream of a DEM cell (compatibility wrapper).
%
%   nodeIdx_up = upSlopeIdx(DEM, row, col)   % GRIDobj, builds FLOWobj
%   nodeIdx_up = upSlopeIdx(FD, row, col)    % FLOWobj, no recomputation
%
%   Returns [giver, receiver] linear indices sorted by giver, as the
%   original. Requires TopoToolbox (Schwanghart and Scherler, 2014).

if isa(DEMorFD, 'FLOWobj')
    FD = DEMorFD;
else
    FD = FLOWobj(DEMorFD);
end
tnode = sub2ind(FD.size, row, col);
nodeIdx_up = post_upstream_edges(FD.ix, FD.ixc, tnode);
end
