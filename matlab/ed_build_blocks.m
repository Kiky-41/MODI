function [rowGen, rowWidth, rowSlope] = ed_build_blocks(a, b, c, Pmin_eff, Pmax_eff, genBlockMW_default, genBlockMW_fine)
%ED_BUILD_BLOCKS Piecewise-linear incremental-cost block decomposition of
%each generator's quadratic cost curve over [Pmin_eff, Pmax_eff]. Shared by
%both the VAM-MODI and NWC-MODI transportation-table builders so the two
%methods only differ in ordering/allocation rule, not in problem data.

NG = length(a);

rowGen   = [];
rowWidth = [];
rowSlope = [];

for i = 1:NG
    cap = Pmax_eff(i) - Pmin_eff(i);
    if cap <= 1e-12
        continue;
    end

    if abs(c(i)) > 1e5 || cap < 30
        targetBlock = genBlockMW_fine;
    else
        targetBlock = genBlockMW_default;
    end

    nBlocks = max(1, ceil(cap / targetBlock));
    blockW  = cap / nBlocks;
    pStart  = Pmin_eff(i);

    for k = 1:nBlocks
        pEnd  = min(Pmax_eff(i), pStart + blockW);
        width = pEnd - pStart;
        if width <= 1e-12
            continue;
        end

        slope = (ed_quad_cost(a(i), b(i), c(i), pEnd) - ...
                 ed_quad_cost(a(i), b(i), c(i), pStart)) / width;

        rowGen(end+1,1)   = i;     %#ok<AGROW>
        rowWidth(end+1,1) = width; %#ok<AGROW>
        rowSlope(end+1,1) = slope; %#ok<AGROW>

        pStart = pEnd;
    end
end

end
