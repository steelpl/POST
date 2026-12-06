function G = rmnode(G, nodes)
% Octave stand-in: remove nodes and their edges, renumber the rest in order.
keepNode = true(G.n, 1); keepNode(nodes) = false;
newId = cumsum(keepNode);
ke = keepNode(G.s) & keepNode(G.t);
G.s = newId(G.s(ke)); G.t = newId(G.t(ke)); G.w = G.w(ke);
G.n = sum(keepNode);
end
