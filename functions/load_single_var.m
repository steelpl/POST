function X = load_single_var(fileName)
%LOAD_SINGLE_VAR Load the only variable stored in a MAT-file.
%   Replaces the eval-based loading of the original scripts.
S = load(fileName);
f = fieldnames(S);
if numel(f) ~= 1
    error('load_single_var:nvars', '%s must contain exactly one variable (found %d).', ...
        fileName, numel(f));
end
X = S.(f{1});
end
