function [X, basis] = ed_vam_initial_bfs(cost, supply, demand)
%ED_VAM_INITIAL_BFS Vogel's Approximation Method initial basic feasible
%solution for a transportation table. Ported unchanged from the original
%ED_VAM_MODI.m VAM_transport function.

[m, n] = size(cost);

s = supply(:);
d = demand(:);

X = zeros(m, n);
basis = false(m, n);

activeRows = true(m, 1);
activeCols = true(n, 1);
tol = 1e-12;

while any(activeRows) && any(activeCols)
    rowPenalty = -inf(m, 1);
    colPenalty = -inf(n, 1);

    for i = 1:m
        if ~activeRows(i), continue; end
        cols = find(activeCols);
        vals = sort(cost(i, cols), 'ascend');
        if numel(vals) >= 2
            rowPenalty(i) = vals(2) - vals(1);
        elseif numel(vals) == 1
            rowPenalty(i) = vals(1);
        end
    end

    for j = 1:n
        if ~activeCols(j), continue; end
        rows = find(activeRows);
        vals = sort(cost(rows, j), 'ascend');
        if numel(vals) >= 2
            colPenalty(j) = vals(2) - vals(1);
        elseif numel(vals) == 1
            colPenalty(j) = vals(1);
        end
    end

    if max(rowPenalty) >= max(colPenalty)
        candRows = find(rowPenalty == max(rowPenalty));
        i = candRows(1);
        cols = find(activeCols);
        [~, ix] = min(cost(i, cols));
        j = cols(ix);
    else
        candCols = find(colPenalty == max(colPenalty));
        j = candCols(1);
        rows = find(activeRows);
        [~, ix] = min(cost(rows, j));
        i = rows(ix);
    end

    alloc = min(s(i), d(j));
    X(i,j) = X(i,j) + alloc;
    basis(i,j) = true;

    s(i) = s(i) - alloc;
    d(j) = d(j) - alloc;

    if s(i) <= tol
        activeRows(i) = false;
    end
    if d(j) <= tol
        activeCols(j) = false;
    end
end

basis = ed_modi_augment_basis(basis);

end
