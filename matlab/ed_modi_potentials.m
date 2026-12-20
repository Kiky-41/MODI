function [u, v] = ed_modi_potentials(cost, basis)
%ED_MODI_POTENTIALS Compute the MODI dual potentials u (rows) and v
%(columns) such that cost(i,j) = u(i)+v(j) for every basic cell.
%
%   Implementation note: the basis is (by construction, via
%   ed_modi_augment_basis) a spanning tree over the m+n row/column nodes,
%   so fixing u(1)=0 uniquely determines every other potential regardless
%   of traversal order. This is computed with a single O(m+n) breadth-
%   first traversal of the basis tree (adjacency list from
%   ed_modi_build_adjacency) instead of the naive repeated full-matrix
%   label-propagation scan, which is algebraically identical but becomes
%   prohibitively slow for the large transportation tables this problem
%   produces (hundreds to low thousands of supply rows).

[m, n] = size(cost);
N = m + n;

adj = ed_modi_build_adjacency(basis);

uv = nan(N, 1);
uv(1) = 0;
visited = false(N, 1);
visited(1) = true;
q = 1;
qHead = 1;

while qHead <= numel(q)
    node = q(qHead);
    qHead = qHead + 1;

    for nb = adj{node}
        if visited(nb)
            continue;
        end
        visited(nb) = true;

        if node <= m && nb > m
            i = node; j = nb - m;
            uv(nb) = cost(i,j) - uv(node);
        else
            i = nb; j = node - m;
            uv(nb) = cost(i,j) - uv(node);
        end

        q(end+1) = nb; %#ok<AGROW>
    end
end

uv(isnan(uv)) = 0; % disconnected node safeguard (should not occur for a valid spanning-tree basis)

u = uv(1:m);
v = uv(m+1:end).';

end
