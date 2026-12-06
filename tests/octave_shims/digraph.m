function G = digraph(s, t, w)
% Octave stand-in: weighted directed graph as a struct (nodes 1..max(s,t)).
G.s = double(s(:)); G.t = double(t(:)); G.w = double(w(:));
G.n = max([G.s; G.t]);
end
