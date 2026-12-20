function adj = ed_modi_adj_remove_edge(adj, i, j, m)
%ED_MODI_ADJ_REMOVE_EDGE Incrementally remove the basis edge for cell
%(i,j) from an adjacency list built by ed_modi_build_adjacency.
rn = i;
cn = m + j;
adj{rn}(adj{rn} == cn) = [];
adj{cn}(adj{cn} == rn) = [];
end
