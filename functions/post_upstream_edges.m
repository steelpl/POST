function E = post_upstream_edges(ix, ixc, outlet)
%POST_UPSTREAM_EDGES All flow edges upstream of an outlet cell.
%
%   E = post_upstream_edges(ix, ixc, outlet)
%
%   ix, ixc  giver and receiver linear indices of a D8 flow network
%            (FLOWobj.ix and FLOWobj.ixc in TopoToolbox)
%   outlet   linear index of the outlet cell
%
%   E        [giver, receiver] rows of every edge whose receiver lies in the
%            upstream area of the outlet, sorted by giver (double). Empty if
%            nothing drains to the outlet. Same output as the original
%            upSlopeIdx loop, using logical masks instead of repeated ismember.

ix = double(ix(:));
ixc = double(ixc(:));
n = max([ix; ixc; outlet]);

inBasin = false(n, 1);
inBasin(outlet) = true;
while true
    newGivers = ix(inBasin(ixc) & ~inBasin(ix));
    if isempty(newGivers); break; end
    inBasin(newGivers) = true;
end

sel = inBasin(ixc);
E = sortrows([ix(sel), ixc(sel)]);

end
