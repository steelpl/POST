function [thr, F, x] = post_ecdf_threshold(v, Fq)
%POST_ECDF_THRESHOLD Value whose empirical CDF is closest to Fq.
%
%   [thr, F, x] = post_ecdf_threshold(v, Fq)
%
%   Reproduces the original procedure: [F, x] = ecdf(v), then the x at
%   min(abs(Fq - F)). NaN values are ignored, as in ecdf. F and x are
%   returned in the same form as ecdf (x(1) = min(v), F(1) = 0) for
%   plotting. thr is NaN when v has no finite values.

v = double(v(:));
v = sort(v(~isnan(v)));
n = numel(v);
if n == 0
    thr = NaN; F = []; x = []; return
end
lastOfRun = [v(1:end-1) ~= v(2:end); true];
xu = v(lastOfRun);
F = [0; find(lastOfRun) / n];
x = [v(1); xu];
[~, k] = min(abs(Fq - F));
thr = x(k);
end
