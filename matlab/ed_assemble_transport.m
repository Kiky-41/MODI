function T = ed_assemble_transport(rowGen, rowWidth, rowSlope, Pd_inc, demandBlockMW, perturbScale) %#ok<INUSD>
%ED_ASSEMBLE_TRANSPORT Build the demand-block columns and dummy column.
% No numerical perturbation is applied to the physical objective. Because
% every real column has a fixed total, an additive per-column term would be
% constant over the feasible set and cannot resolve optimizer or pivot ties.
% Ties are handled lexicographically in the BFS and MODI routines. Row ORDER
% must already be decided by the caller (VAM sorts by ascending slope, NWC
% keeps generator order). The legacy perturbScale argument is accepted only
% for call compatibility and is deliberately ignored.

supply = rowWidth(:);
totalSupply = sum(supply);

if totalSupply + 1e-9 < Pd_inc
    error('ed_assemble_transport:capacity', 'Insufficient incremental capacity.');
end

nFullD = floor(Pd_inc / demandBlockMW);
remD   = Pd_inc - nFullD * demandBlockMW;
demand = [repmat(demandBlockMW, nFullD, 1); remD];
demand = demand(demand > 1e-10);

nR = length(supply);
nD = length(demand);

costReal = repmat(rowSlope(:), 1, nD);

unused = totalSupply - sum(demand);
hasDummy = unused > 1e-10;

if hasDummy
    dummyCost = max(costReal(:)) + max(1, abs(max(costReal(:)))) + 1e3;
    cost = [costReal, dummyCost * ones(nR,1)];
    demand = [demand; unused];
    isDummyCol = [false(nD,1); true];
else
    cost = costReal;
    isDummyCol = false(nD,1);
end

T.cost       = cost;
T.supply     = supply;
T.demand     = demand;
T.rowGen     = rowGen(:);
T.rowWidth   = rowWidth(:);
T.rowSlope   = rowSlope(:);
T.isDummyCol = isDummyCol;

end
