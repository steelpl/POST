function [idx, V] = m2v(idx, M)
%M2V Values of a 2D/3D grid at selected cells (vectorised).
%
%   [idx, V] = m2v(idx, M)
%
%   idx  linear cell indices (any shape; made unique and sorted)
%   M    rows x cols x nT grid, or a vector of rows*cols cells
%   V    numel(idx) x nT values (double)
%
%   Kept for compatibility; the new scripts index reshaped grids directly.

idx = unique(idx(:));
nT = size(M, 3);
if isvector(M) && nT == 1
    V = double(M(idx));
    V = V(:);
else
    M = reshape(M, [], nT);
    V = double(M(idx, :));
end
end
