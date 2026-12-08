function [topo, row, col] = post_synthetic_catchment(nr, nc, seed, minCells)
%POST_SYNTHETIC_CATCHMENT Random D8 flow tree on an nr x nc grid (example and tests).
%
%   [topo, row, col] = post_synthetic_catchment(nr, nc, seed, minCells)
%
%   topo has the fields produced by prep_topography (siz, cellDeg, ix, ixc,
%   flowDist, slope, elev, CN). The station (row, col) drains at least
%   minCells cells. No TopoToolbox needed.

if nargin < 4; minCells = 20; end
set_seed(seed);
n = nr * nc;
cellDeg = 0.05;

% randomised BFS spanning tree towards the DEM outlet (last cell)
recv = zeros(n, 1);
dist = Inf(n, 1);
root = n;
dist(root) = 0;
queue = root;
visited = false(n, 1); visited(root) = true;
order = root;
while ~isempty(queue)
    k = queue(randi(numel(queue)));
    queue(queue == k) = [];
    [r, c] = ind2sub([nr, nc], k);
    nb = [];
    for dr = -1:1
        for dc = -1:1
            rr = r + dr; cc = c + dc;
            if (dr || dc) && rr >= 1 && rr <= nr && cc >= 1 && cc <= nc
                nb(end+1) = sub2ind([nr, nc], rr, cc); %#ok<AGROW>
            end
        end
    end
    nb = nb(~visited(nb));
    nb = nb(randperm(numel(nb)));
    nb = nb(1:min(numel(nb), max(1, ceil(numel(nb) * 0.7))));   % leave some for later -> irregular tree
    for m = nb
        [r2, c2] = ind2sub([nr, nc], m);
        step = cellDeg * sqrt((r2 - r)^2 + (c2 - c)^2);
        recv(m) = k;
        dist(m) = dist(k) + step;
        visited(m) = true;
        queue(end+1) = m; %#ok<AGROW>
        order(end+1) = m; %#ok<AGROW>
    end
    if isempty(queue) && ~all(visited)
        % reconnect any isolated cell to a visited neighbour
        k2 = find(~visited, 1);
        [r, c] = ind2sub([nr, nc], k2);
        for dr = -1:1
            for dc = -1:1
                rr = r + dr; cc = c + dc;
                if rr >= 1 && rr <= nr && cc >= 1 && cc <= nc
                    m = sub2ind([nr, nc], rr, cc);
                    if visited(m) && ~visited(k2)
                        recv(k2) = m;
                        dist(k2) = dist(m) + cellDeg * sqrt(dr^2 + dc^2);
                        visited(k2) = true; queue = k2; order(end+1) = k2; %#ok<AGROW>
                    end
                end
            end
        end
    end
end

% topologically sorted edges (upstream first), as in FLOWobj
ord = fliplr(order);
ord = ord(recv(ord) > 0);
topo.siz = [nr, nc];
topo.cellDeg = cellDeg;
topo.ix = ord(:);
topo.ixc = recv(ord(:));
topo.flowDist = 6371 * (pi / 180) * dist;               % km
topo.slope = 0.001 + 0.03 * rand(n, 1);                 % m/m
topo.elev = 50 + 2 * topo.flowDist + 5 * rand(n, 1);    % m
topo.CN = 55 + 35 * rand(n, 1);

% station: a cell with at least minCells upstream cells
up = ones(n, 1);
for k = 1:numel(topo.ix)
    up(topo.ixc(k)) = up(topo.ixc(k)) + up(topo.ix(k));
end
cand = find(up >= minCells & up <= max(minCells, 4 * minCells) & (1:n)' ~= root);
if isempty(cand); cand = find(up >= minCells); end
k = cand(randi(numel(cand)));
[row, col] = ind2sub([nr, nc], k);
end

function set_seed(seed)
if exist('OCTAVE_VERSION', 'builtin')
    rand('state', seed); randn('state', seed); %#ok<RAND>
else
    rng(seed, 'twister');
end
end
