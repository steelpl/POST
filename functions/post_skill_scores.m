function S = post_skill_scores(abcd)
%POST_SKILL_SCORES Contingency-table skill scores.
%   S = post_skill_scores(abcd), abcd = [hits, false alarms, misses,
%   correct rejections] (one row per station).
%   S columns: PC, TS (CSI), FOH, POD, PSS.
a = abcd(:, 1); b = abcd(:, 2); c = abcd(:, 3); d = abcd(:, 4);
PC  = (a + d) ./ (a + b + c + d);
TS  = a ./ (a + b + c);
FOH = a ./ (a + b);
POD = a ./ (a + c);
PSS = POD - b ./ (b + d);
S = [PC, TS, FOH, POD, PSS];
end
