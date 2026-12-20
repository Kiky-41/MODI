function T = ed_build_transport_vam(a, b, c, Pmin_eff, Pmax_eff, Pd_inc, genBlockMW_default, genBlockMW_fine, demandBlockMW, perturbScale)
%ED_BUILD_TRANSPORT_VAM Build the transportation table for the VAM-MODI
%method: incremental blocks sorted by ascending marginal cost (slope),
%exactly as in the original ED_VAM_MODI.m.

[rowGen, rowWidth, rowSlope] = ed_build_blocks(a, b, c, Pmin_eff, Pmax_eff, ...
    genBlockMW_default, genBlockMW_fine);

[~, ord] = sort(rowSlope, 'ascend');
rowGen   = rowGen(ord);
rowWidth = rowWidth(ord);
rowSlope = rowSlope(ord);

T = ed_assemble_transport(rowGen, rowWidth, rowSlope, Pd_inc, demandBlockMW, perturbScale);

end
