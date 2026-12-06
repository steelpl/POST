%% ========================================================================
%%   This Matlab script finds all connected nodes toward upstream directions
%%
%%   It calls the following functions:
%%   TopoToolbox (https://topotoolbox.wordpress.com/)
%%      - Schwanghart, W., & Scherler, D. (2014). Short Communication: TopoToolbox 2-MATLAB-based 
%%        software for topographic analysis and modeling in Earth surface sciences. Earth Surface Dynamics, 2(1), 1. 
%%
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

function nodeIdx_up = upSlopeIdx(DEM, row, col) 

FD = FLOWobj(DEM); % flow direction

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