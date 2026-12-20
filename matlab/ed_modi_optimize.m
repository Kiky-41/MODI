function [X, basis, objHist, realObjHist] = ed_modi_optimize(cost, X0, basis0, tol, maxIter, EPS_BFS, stallLimit, objRelTol, dummyMask)
%ED_MODI_OPTIMIZE Shared MODI (Modified Distribution) optimizer for a
%transportation table, starting from an initial BFS (X0,basis0). Used by
%BOTH the VAM-MODI and NWC-MODI methods -- they only differ in how the
%initial BFS was built. Algorithmically identical to the MODI_transport
%function duplicated in both original scripts (same pivoting rule, same
%tie-breaking, same stalling/iteration safeguards); the only change is a
%performance one, explained below.
%
%   dummyMask (optional, same size as cost, logical): marks the dummy/
%   slack column(s) used to absorb unused supply capacity so the LP has
%   somewhere to route it (see ed_assemble_transport.m). Those columns are
%   priced at an artificial sentinel cost (larger than every real block
%   cost) purely to steer the optimizer away from them -- they carry no
%   real dispatch meaning. objHist (the FULL sum(X.*cost), dummy included)
%   is what the optimizer actually steers by and is returned unchanged for
%   backward compatibility, but it is NOT a real-IDR dispatch cost: with
%   ~1,000+ supply rows and typically only a fraction of total capacity
%   needed, unused capacity routed to the dummy column can be thousands of
%   MW, and multiplying that by the sentinel cost dominates objHist by
%   1-2 orders of magnitude over the real dispatch cost. realObjHist sums
%   ONLY the non-dummy cells -- i.e. actual allocated-block-cost -- so
%   (realObjHist + baseline-cost-at-Pmin) is a genuine, comparable-in-IDR
%   "best-so-far cost per pivot" trace, the transportation-formulation
%   analogue of the metaheuristics' best-so-far fitness history. Omit (or
%   pass []) for the original behavior (realObjHist == objHist, i.e. no
%   dummy column to exclude).
%
%   Performance note: a non-degenerate MODI pivot changes the basis by
%   exactly one edge in, one edge out. The original approach of rebuilding
%   the whole row/column adjacency structure from the basis matrix on
%   every iteration (inside the potentials and cycle-finding steps) is
%   the dominant cost for the large transportation tables this Economic
%   Dispatch problem produces (hundreds to low thousands of supply rows):
%   it turns a handful of pivots into an O((m+n)*iterations) cost. Here
%   the adjacency list is built ONCE and then updated incrementally
%   (add/remove one edge) after each pivot; the rare degenerate cases that
%   touch more than the two pivot cells (via the basis-augmentation
%   safety net below) are detected and handled by falling back to a full
%   rebuild for that single iteration. The sequence of pivots, and hence
%   the final X and basis, is unchanged.
%
%   Stall detection: two DISTINCT conditions are tracked with separate
%   counters, deliberately not conflated into one:
%     (1) degenCount -- consecutive pivots with theta<=EPS_BFS (a
%         degenerate pivot: the basis changes but X does not move). Large,
%         highly-degenerate transportation tables (this Economic Dispatch
%         reformulation routinely has 1,000+ supply rows with many
%         equal/near-equal block costs) legitimately need runs of several
%         such pivots to navigate off a degenerate vertex; this is normal
%         anti-cycling behaviour, not lack of progress, so it is allowed a
%         much longer leash (degenStallLimit) before being treated as a
%         genuine stall.
%     (2) stallCount -- consecutive iterations where the OBJECTIVE itself
%         fails to improve by more than objRelTol (relative). This is the
%         real "no progress" signal and keeps the original, tighter
%         stallLimit. Conflating the two (as an earlier version of this
%         function did, incrementing one shared counter from both
%         conditions) double-counted degenerate-but-still-converging runs
%         and could trip early termination well before the tour of
%         degenerate pivots actually stalled the objective.
%   Either counter reaching its limit returns the best-objective (X,basis)
%   seen so far -- never a worse one -- so early termination only ever
%   costs optimality margin, not correctness.

[m, n] = size(cost);

if nargin < 9 || isempty(dummyMask)
    dummyMask = false(m, n);
end
realMask = ~dummyMask;

X = X0;
basis = ed_modi_augment_basis(basis0);
adj = ed_modi_build_adjacency(basis);

prevObj = sum(sum(X .* cost));
bestObj = prevObj;
bestX = X;
bestBasis = basis;
stallCount = 0;
degenCount = 0;
degenStallLimit = max(10 * stallLimit, 300);
objHist = prevObj;
realObjHist = sum(sum((X .* cost) .* realMask));

iter = 0;
while iter < maxIter
    iter = iter + 1;

    [u, v] = ed_modi_potentials_adj(cost, adj, m, n);
    delta = cost - (u + v);
    delta(basis) = inf;

    minDelta = min(delta(:));
    if minDelta >= -tol
        break;
    end

    % Deterministic row-major lexicographic entering-cell rule. MATLAB's
    % linear indexing is column-major, so explicitly sort tied (row,column)
    % pairs rather than relying on min(delta(:)).
    enterCandidates = find(abs(delta - minDelta) <= 10 * eps(max(1, abs(minDelta))));
    [enterRows, enterCols] = ind2sub([m, n], enterCandidates);
    [~, enterOrder] = sortrows([enterRows, enterCols], [1 2]);
    rEnter = enterRows(enterOrder(1));
    cEnter = enterCols(enterOrder(1));

    cycleCells = ed_modi_find_cycle_adj(adj, m, rEnter, cEnter);
    if isempty(cycleCells)
        warning('ed_modi_optimize:noCycle', 'MODI cycle not found; best current transportation solution is returned.');
        X = bestX;
        basis = bestBasis;
        return;
    end

    plusIdx  = 1:2:size(cycleCells,1);
    minusIdx = 2:2:size(cycleCells,1);

    minusCells = cycleCells(minusIdx,:);
    minusVals = zeros(size(minusCells,1),1);
    for k = 1:size(minusCells,1)
        minusVals(k) = X(minusCells(k,1), minusCells(k,2));
    end

    theta = min(minusVals);

    if theta <= EPS_BFS
        degenCount = degenCount + 1;
        if degenCount >= degenStallLimit
            warning('ed_modi_optimize:stalled', 'MODI stopped early due to stalling (degenerate-pivot limit); best current transportation solution is returned.');
            X = bestX;
            basis = bestBasis;
            return;
        end
    else
        degenCount = 0;
    end

    for k = plusIdx
        i = cycleCells(k,1);
        j = cycleCells(k,2);
        X(i,j) = X(i,j) + theta;
    end

    for k = minusIdx
        i = cycleCells(k,1);
        j = cycleCells(k,2);
        X(i,j) = X(i,j) - theta;
        if abs(X(i,j)) < EPS_BFS
            X(i,j) = 0;
        end
    end

    basis(rEnter, cEnter) = true;
    adj = ed_modi_adj_add_edge(adj, rEnter, cEnter, m);

    leaveCandidates = [];
    for k = 1:size(minusCells,1)
        i = minusCells(k,1);
        j = minusCells(k,2);
        if abs(X(i,j)) <= EPS_BFS
            leaveCandidates(end+1,:) = [i j]; %#ok<AGROW>
        end
    end

    if isempty(leaveCandidates)
        leaveCandidates = minusCells(1,:);
    end

    % Deterministic row-major lexicographic leaving-cell rule among all
    % zeroed minus cells; no objective coefficient is modified.
    leaveCandidates = sortrows(leaveCandidates, [1 2]);
    iLeave = leaveCandidates(1,1);
    jLeave = leaveCandidates(1,2);

    basis(iLeave, jLeave) = false;
    adj = ed_modi_adj_remove_edge(adj, iLeave, jLeave, m);
    X(iLeave, jLeave) = 0;

    nnzIncremental = nnz(basis); % should be m+n-1 in the (overwhelmingly common) non-degenerate case

    basisOr = (X > EPS_BFS) | basis;
    orChanged = any(basisOr(:) ~= basis(:));
    basis = basisOr;

    basis = ed_modi_augment_basis(basis);

    if orChanged || nnz(basis) ~= nnzIncremental
        % Rare degenerate path touched more than the two pivot cells --
        % fall back to a full, guaranteed-correct adjacency rebuild for
        % this iteration instead of trying to patch it incrementally.
        adj = ed_modi_build_adjacency(basis);
    end

    curObj = sum(sum(X .* cost));
    objHist(end+1,1) = curObj; %#ok<AGROW>
    realObjHist(end+1,1) = sum(sum((X .* cost) .* realMask)); %#ok<AGROW>

    if curObj < bestObj
        bestObj = curObj;
        bestX = X;
        bestBasis = basis;
    end

    if abs(prevObj - curObj) < objRelTol * max(1, abs(prevObj))
        stallCount = stallCount + 1;
    else
        stallCount = 0;
    end
    prevObj = curObj;

    if stallCount >= stallLimit
        warning('ed_modi_optimize:stalled', 'MODI stopped early due to stalling (objective-plateau limit); best current transportation solution is returned.');
        X = bestX;
        basis = bestBasis;
        return;
    end
end

if iter >= maxIter
    warning('ed_modi_optimize:maxIter', 'MODI reached maximum iterations; best current transportation solution is returned.');
    X = bestX;
    basis = bestBasis;
end

end
