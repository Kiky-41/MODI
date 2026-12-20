function cycleCells = ed_modi_find_cycle(basis, rEnter, cEnter)
%ED_MODI_FIND_CYCLE Find the unique closed loop (cycle) formed when the
%non-basic cell (rEnter,cEnter) enters the basis, via BFS on the bipartite
%basis graph (adjacency list from ed_modi_build_adjacency -- see the
%performance note in ed_modi_potentials.m).
[m, ~] = size(basis);
N = size(basis,1) + size(basis,2);

adj = ed_modi_build_adjacency(basis);

startNode  = rEnter;
targetNode = m + cEnter;

prev = zeros(N, 1);
visited = false(N, 1);
q = startNode;
qHead = 1;
visited(startNode) = true;
found = false;

while qHead <= numel(q)
    u = q(qHead);
    qHead = qHead + 1;

    if u == targetNode
        found = true;
        break;
    end

    for v = adj{u}
        if ~visited(v)
            visited(v) = true;
            prev(v) = u;
            q(end+1) = v; %#ok<AGROW>
        end
    end
end

if ~found
    cycleCells = [];
    return;
end

nodePath = targetNode;
cur = targetNode;
while cur ~= startNode
    cur = prev(cur);
    nodePath = [cur; nodePath]; %#ok<AGROW>
end

pathCells = zeros(length(nodePath)-1, 2);
for k = 1:length(nodePath)-1
    u = nodePath(k);
    v = nodePath(k+1);
    if u <= m && v > m
        pathCells(k,:) = [u, v-m];
    else
        pathCells(k,:) = [v, u-m];
    end
end

cycleCells = [rEnter, cEnter; pathCells];

end
