%% Original upSlopeIdx loop (POST v1.0) with the FLOWobj passed in as a struct
%% (fields ix, ixc) and the grid size given. Used only by tests/run_tests.m.
function nodeIdx_up = legacy_upSlopeIdx_core(FD, DEMZ, row, col)
DEM.Z = DEMZ;
tnode = sub2ind(size(DEM.Z), row, col); % strating node
test_nr = 0;

nodeIdx_up = []; 
while test_nr == 0 % Upstream detection
    test_nr = 1;
    
    idx = ismember(FD.ixc,tnode); % I am a receiver
    tnode = FD.ix(idx,1); % Who is the giver? => Can be plural
    nodeIdx_up = [nodeIdx_up;FD.ix(idx,1), FD.ixc(idx,1)];
    
    test_nr = isempty(tnode);    
    
end % end while

nodeIdx_up = sortrows(nodeIdx_up);
nodeIdx_up = double(nodeIdx_up);

end