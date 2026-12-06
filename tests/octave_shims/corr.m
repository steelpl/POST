function r = corr(x, y, varargin)
% Octave stand-in: Pearson, pairwise rows, two vectors.
ok = ~isnan(x) & ~isnan(y); x = x(ok); y = y(ok);
if numel(x) < 2; r = NaN; return; end
x = x - mean(x); y = y - mean(y);
r = sum(x .* y) / sqrt(sum(x.^2) * sum(y.^2));
end
