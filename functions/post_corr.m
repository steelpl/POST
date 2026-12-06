function R = post_corr(x, y)
%POST_CORR Pearson correlation using pairwise-complete observations.
%   Same as corr(x, y, 'type', 'Pearson', 'rows', 'pairwise') for two
%   vectors, without the Statistics Toolbox. NaN if fewer than 2 pairs.
x = double(x(:)); y = double(y(:));
ok = ~isnan(x) & ~isnan(y);
x = x(ok); y = y(ok);
if numel(x) < 2
    R = NaN; return
end
x = x - mean(x); y = y - mean(y);
R = sum(x .* y) / sqrt(sum(x.^2) * sum(y.^2));
end
