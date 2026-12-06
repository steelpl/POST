function s = nansum(x, dim)
if nargin < 2; dim = find(size(x) ~= 1, 1); if isempty(dim); dim = 1; end; end
x(isnan(x)) = 0;
s = sum(x, dim);
end
