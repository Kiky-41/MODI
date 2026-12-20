function P = ed_rebalance(P, Pd, Pmin_eff, Pmax_eff)
%ED_REBALANCE Project a dispatch vector onto the power-balance equality
%constraint sum(P) = Pd while respecting box limits [Pmin_eff, Pmax_eff].
%
%   Used both as light post-processing after the transportation-based
%   methods (VAM-MODI / NWC-MODI) and as the repair operator applied to
%   every candidate solution inside the population-based metaheuristics
%   (PSO / ABC / GWO), so all methods resolve small mismatches the same
%   principled way instead of each inventing its own fix-up.

maxIter = 30;
tol = 1e-8;

P = P(:);
P = min(Pmax_eff(:), max(Pmin_eff(:), P));

for it = 1:maxIter
    mismatch = Pd - sum(P);
    if abs(mismatch) <= 1e-6
        break;
    end

    if mismatch > 0
        spare = Pmax_eff(:) - P;
        idx = spare > tol;
        if any(idx)
            P(idx) = P(idx) + spare(idx) * mismatch / sum(spare(idx));
        else
            break;
        end
    else
        reduc = P - Pmin_eff(:);
        idx = reduc > tol;
        if any(idx)
            P(idx) = P(idx) + reduc(idx) * mismatch / sum(reduc(idx));
        else
            break;
        end
    end

    P = min(Pmax_eff(:), max(Pmin_eff(:), P));
end

end
