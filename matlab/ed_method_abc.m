function R = ed_method_abc(unit_data, load_demand, opts, commitMask)
%ED_METHOD_ABC Economic Dispatch solved per-hour by the Artificial Bee
%Colony algorithm (Karaboga) directly on the 42-dimensional continuous
%dispatch vector, with the same equality-constraint repair
%(ed_repair_population / ed_rebalance) used by PSO and GWO so all three
%metaheuristics are compared on equal footing. Run on the shared
%ed_run_horizon driver.
%
%   Employed-bee phase: each food source x_i produces a neighbour by
%   perturbing ONE random dimension, v_i(j) = x_i(j) + phi*(x_i(j)-x_k(j))
%   with phi~U(-1,1) and k a random different food source (classic ABC
%   neighbour move); greedy replacement if v_i is better.
%   Onlooker-bee phase: NP onlookers pick a food source by fitness-
%   proportionate (roulette-wheel) selection and repeat the same move.
%   Scout-bee phase: any food source whose improvement "trial" counter
%   exceeds `limit` is abandoned and reinitialized at random.
%
%   Reproducibility: each (trial, hour) draws its own RNG stream from
%   opts.seed (default 0) combined with the hour index, via rng().
%
%   Fitness-evaluation counting: local_solve_hour returns a 3rd output,
%   nEvals, counting every individual ed_fitness_population call this hour
%   (1 initial batch of NP, then EMPLOYED-phase evaluates NP candidates one
%   at a time, ONLOOKER-phase evaluates another NP one at a time, and the
%   SCOUT phase evaluates however many food sources were abandoned that
%   iteration). Added in response to a reviewer request to audit
%   evaluation-budget fairness across the five metaheuristics: at the
%   shared NP=40/maxIter=150 defaults, ABC's employed+onlooker phases
%   alone already give it ROUGHLY DOUBLE the fitness-evaluation budget per
%   hour of PSO/GWO/ACO/BA (which evaluate their population once per
%   iteration, not twice) -- a real asymmetry this counter now makes
%   directly measurable rather than assumed from population*iterations.

if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

NP      = ed_getopt(opts, 'abcNP', 40);
maxIter = ed_getopt(opts, 'abcMaxIter', 150);
limit   = ed_getopt(opts, 'abcLimit', []); % [] -> derived from NP*NG inside solver
seed    = ed_getopt(opts, 'seed', 0);

R = ed_run_horizon('ABC', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd,NP,maxIter,limit,seed,t), commitMask);

end

function [P_opt, hist, nEvals] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, NP, maxIter, limit, seed, t)

rng(seed * 100000 + t);

NG = length(a);
if isempty(limit)
    limit = max(10, round(0.6 * NP * NG));
end

X = ed_init_population(NP, Pmin_eff, Pmax_eff, Pd);
F = ed_fitness_population(X, a, b, c);
nEvals = size(X, 1);
trialCount = zeros(NP, 1);

[bestF, bestIdx] = min(F);
bestX = X(bestIdx, :);

hist = zeros(maxIter, 1);

for it = 1:maxIter

    % ---- Employed bee phase ----
    % Random draws are batched (one vectorized call per phase instead of
    % one scalar randi()/rand() call per bee) purely for interpreter
    % performance in MATLAB/Octave -- the per-bee move itself (perturb one
    % random dimension against a random different food source) and the
    % greedy accept/reject rule are unchanged.
    idxAll = (1:NP).';
    kRaw = randi(NP - 1, NP, 1);
    kAll = kRaw + (kRaw >= idxAll); % random k in 1..NP, k~=i
    jAll = randi(NG, NP, 1);
    phiAll = -1 + 2 * rand(NP, 1);

    for i = 1:NP
        k = kAll(i);
        j = jAll(i);

        v = X(i, :);
        v(j) = X(i, j) + phiAll(i) * (X(i, j) - X(k, j));
        v = min(Pmax_eff(:).', max(Pmin_eff(:).', v));
        v = ed_rebalance(v.', Pd, Pmin_eff, Pmax_eff).';

        fv = ed_fitness_population(v, a, b, c);
        nEvals = nEvals + 1;
        if fv < F(i)
            X(i, :) = v;
            F(i) = fv;
            trialCount(i) = 0;
        else
            trialCount(i) = trialCount(i) + 1;
        end
    end

    % ---- Onlooker bee phase (fitness-proportionate selection) ----
    shifted = F - min(F);
    fit = 1 ./ (1 + shifted);
    prob = fit / sum(fit);
    cumProb = cumsum(prob);

    rAll = rand(NP, 1);
    selAll = zeros(NP, 1);
    for q = 1:NP
        i = find(cumProb >= rAll(q), 1, 'first');
        if isempty(i)
            i = NP;
        end
        selAll(q) = i;
    end
    kRaw2 = randi(NP - 1, NP, 1);
    kAll2 = kRaw2 + (kRaw2 >= selAll);
    jAll2 = randi(NG, NP, 1);
    phiAll2 = -1 + 2 * rand(NP, 1);

    for q = 1:NP
        i = selAll(q);
        k = kAll2(q);
        j = jAll2(q);

        v = X(i, :);
        v(j) = X(i, j) + phiAll2(q) * (X(i, j) - X(k, j));
        v = min(Pmax_eff(:).', max(Pmin_eff(:).', v));
        v = ed_rebalance(v.', Pd, Pmin_eff, Pmax_eff).';

        fv = ed_fitness_population(v, a, b, c);
        nEvals = nEvals + 1;
        if fv < F(i)
            X(i, :) = v;
            F(i) = fv;
            trialCount(i) = 0;
        else
            trialCount(i) = trialCount(i) + 1;
        end
    end

    % ---- Scout bee phase ----
    scouts = find(trialCount > limit);
    for s = scouts.'
        X(s, :) = ed_init_population(1, Pmin_eff, Pmax_eff, Pd);
        F(s) = ed_fitness_population(X(s, :), a, b, c);
        nEvals = nEvals + 1;
        trialCount(s) = 0;
    end

    [curBestF, curIdx] = min(F);
    if curBestF < bestF
        bestF = curBestF;
        bestX = X(curIdx, :);
    end

    hist(it) = bestF;
end

P_opt = bestX(:);

end
