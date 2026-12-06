function m = nanmean(x, dim)
if nargin < 2; dim = find(size(x) ~= 1, 1); if isempty(dim); dim = 1; end; end
v = ~isnan(x); x(~v) = 0;
m = sum(x, dim) ./ sum(v, dim);
end
