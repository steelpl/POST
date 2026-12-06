function D = distances(G)
% Octave stand-in: all-pairs shortest path lengths, D(i,j) from i to j.
% Floyd-Warshall; NaN edge weights never shorten a path (as in Dijkstra).
D = Inf(G.n); D(1:G.n+1:end) = 0;
for e = 1:numel(G.s)
    if G.s(e) ~= G.t(e)
        D(G.s(e), G.t(e)) = min(D(G.s(e), G.t(e)), G.w(e));
    end
end
for k = 1:G.n
    D = min(D, D(:, k) + D(k, :));
end
end
