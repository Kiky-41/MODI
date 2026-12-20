function T = ed_build_transport_nwc(a, b, c, Pmin_eff, Pmax_eff, Pd_inc, genBlockMW_default, genBlockMW_fine, demandBlockMW, perturbScale)
%ED_BUILD_TRANSPORT_NWC Build the transportation table for the NWC-MODI
%method: incremental blocks kept in natural generator order (no slope
%sorting), exactly as in the original ED_NWC_MODI.m build_transport_table_nwc.

[rowGen, rowWidth, rowSlope] = ed_build_blocks(a, b, c, Pmin_eff, Pmax_eff, ...
    genBlockMW_default, genBlockMW_fine);

T = ed_assemble_transport(rowGen, rowWidth, rowSlope, Pd_inc, demandBlockMW, perturbScale);

end
