function comp = ed_modi_components(basis)
%ED_MODI_COMPONENTS Connected components of the bipartite basis graph
%(rows 1..m, columns m+1..m+n). Ported from get_components_basis.
[m, n] = size(basis);
N = m + n;
adj = ed_modi_build_adjacency(basis);

comp = zeros(N, 1);
cid = 0;

for s = 1:N
    if comp(s) ~= 0
        continue;
    end

    cid = cid + 1;
    q = s;
    comp(s) = cid;

    while ~isempty(q)
        u = q(1);
        q(1) = [];

        for v = adj{u}
            if comp(v) == 0
                comp(v) = cid;
                q(end+1) = v; %#ok<AGROW>
            end
        end
    end
end

end
