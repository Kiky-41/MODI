function [u, v] = ed_modi_potentials_adj(cost, adj, m, n)
%ED_MODI_POTENTIALS_ADJ Same as ed_modi_potentials, but takes an already
%built adjacency list (see ed_modi_build_adjacency / the incremental
%maintenance in ed_modi_optimize) instead of rebuilding it from the basis
%matrix every call. This is the hot-path version used inside the MODI
%pivot loop.
N = m + n;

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

uv(isnan(uv)) = 0;

u = uv(1:m);
v = uv(m+1:end).';

end
