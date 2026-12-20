function [X, basis] = ed_nwc_initial_bfs(cost, supply, demand) %#ok<INUSD>
%ED_NWC_INITIAL_BFS North-West Corner Rule initial basic feasible solution
%for a transportation table. Ported unchanged from the original
%ED_NWC_MODI.m NWC_transport function.

m = length(supply);
n = length(demand);

s = supply(:);
d = demand(:);

X = zeros(m, n);
basis = false(m, n);

i = 1;
j = 1;
tol = 1e-12;

while i <= m && j <= n
    alloc = min(s(i), d(j));
    X(i,j) = alloc;
    basis(i,j) = true;

    s(i) = s(i) - alloc;
    d(j) = d(j) - alloc;

    rowDone = s(i) <= tol;
    colDone = d(j) <= tol;

    if rowDone && colDone
        if i < m && j < n
            i = i + 1;
            j = j + 1;
        elseif i < m
            i = i + 1;
        elseif j < n
            j = j + 1;
        else
            break;
        end
    elseif rowDone
        i = i + 1;
    elseif colDone
        j = j + 1;
    end
end

basis = ed_modi_augment_basis(basis);

end
