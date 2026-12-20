function adj = ed_modi_adj_add_edge(adj, i, j, m)
%ED_MODI_ADJ_ADD_EDGE Incrementally add the basis edge for cell (i,j) to
%an adjacency list built by ed_modi_build_adjacency.
rn = i;
cn = m + j;
adj{rn}(end+1) = cn;
adj{cn}(end+1) = rn;
end
