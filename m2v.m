%% ========================================================================
%%   This Matlab script is converts a whole 3D matrix (M) to column vectors of designated grid cells (idx)
%%
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

function [idx,V] = m2v(idx, M) 

idx = sortrows(unique(idx(:)));

[rr, cc, dd] = size(M);

V = NaN(size(idx,1), dd);
for i = 1:size(idx,1)
    [r, c] = ind2sub([rr, cc], idx(i));
    
    for j = 1:dd
        V(i, j) = M(r, c, j);
        
    end
    
end    

end