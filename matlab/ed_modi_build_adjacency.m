function adj = ed_modi_build_adjacency(basis)
%ED_MODI_BUILD_ADJACENCY Build an adjacency list (cell array over the
%m+n row/column nodes) for the bipartite basis graph, using preallocated
%arrays (degree counted first, then filled by index) instead of
%incremental end+1 growth. This is purely a performance optimization of
%a step shared by ed_modi_potentials and ed_modi_find_cycle -- for the
%large transportation tables this Economic Dispatch problem produces
%(hundreds to low thousands of supply rows), the naive end+1 version
%dominates MODI's runtime. Result is identical to building it the naive
%way; only the construction cost changes.

[m, n] = size(basis);
N = m + n;

[rows, cols] = find(basis);
nE = numel(rows);

rowDeg = accumarray(rows, 1, [m, 1]);
colDeg = accumarray(cols, 1, [n, 1]);
deg = [rowDeg; colDeg];

adj = cell(N, 1);
for k = 1:N
    adj{k} = zeros(1, deg(k));
end

ptr = ones(N, 1);
for k = 1:nE
    r = rows(k);
    c = cols(k);
    rn = r;
    cn = m + c;

    adj{rn}(ptr(rn)) = cn;
    ptr(rn) = ptr(rn) + 1;

    adj{cn}(ptr(cn)) = rn;
    ptr(cn) = ptr(cn) + 1;
end

end
