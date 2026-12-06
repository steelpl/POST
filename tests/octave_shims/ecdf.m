function [f, x] = ecdf(y)
y = sort(y(~isnan(y))); n = numel(y);
if n == 0; error('ecdf:empty', 'No data'); end
last = [y(1:end-1) ~= y(2:end); true];
f = [0; find(last) / n]; x = [y(1); y(last)];
end
