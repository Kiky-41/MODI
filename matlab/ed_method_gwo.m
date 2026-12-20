function R = ed_method_gwo(unit_data, load_demand, opts, commitMask)
%ED_METHOD_GWO Economic Dispatch solved per-hour by the Grey Wolf
%Optimizer (Mirjalili et al.) directly on the 42-dimensional continuous
%dispatch vector, with the same equality-constraint repair
%(ed_repair_population / ed_rebalance) used by PSO and ABC. Run on the
%shared ed_run_horizon driver.
%
%   Standard GWO: the three best wolves found so far (alpha, beta, delta)
%   each pull every wolf towards themselves by a random, shrinking amount
%   (control parameter a decays linearly 2->0 over the iteration budget);
%   the new position is the average of the three pulls.
%
%   Reproducibility: each (trial, hour) draws its own RNG stream from
%   opts.seed (default 0) combined with the hour index, via rng().
%
%   Fitness-evaluation counting: local_solve_hour returns a 3rd output,
%   nEvals, counting every row passed through ed_fitness_population this
%   hour (1 initial batch of NP + 1 batch of NP per iteration =
%   NP*(1+maxIter) at the shared defaults, identical in form to PSO/ACO/BA)
%   -- summed by ed_run_horizon.m into R.total_func_evals, added in
%   response to a reviewer request to audit evaluation-budget fairness
%   across the five metaheuristics (see ed_method_abc.m, which evaluates
%   twice as many candidates per iteration as GWO/PSO/ACO/BA do).

if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

NP      = ed_getopt(opts, 'gwoNP', 40);
maxIter = ed_getopt(opts, 'gwoMaxIter', 150);
seed    = ed_getopt(opts, 'seed', 0);

R = ed_run_horizon('GWO', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd,NP,maxIter,seed,t), commitMask);

end

function [P_opt, hist, nEvals] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, NP, maxIter, seed, t)

rng(seed * 100000 + t);

NG = length(a);
lo = Pmin_eff(:).';
hi = Pmax_eff(:).';

X = ed_init_population(NP, Pmin_eff, Pmax_eff, Pd);
F = ed_fitness_population(X, a, b, c);
nEvals = size(X, 1);

[sortedF, ord] = sort(F, 'ascend');
alpha = X(ord(1), :); alphaF = sortedF(1);
beta  = X(ord(2), :); betaF  = sortedF(2);
delta = X(ord(3), :); deltaF = sortedF(3);

hist = zeros(maxIter, 1);

for it = 1:maxIter
    if maxIter > 1
        aCoef = 2 - 2 * (it - 1) / (maxIter - 1);
    else
        aCoef = 2;
    end

    A1 = 2 * aCoef * rand(NP, NG) - aCoef;
    C1 = 2 * rand(NP, NG);
    D_alpha = abs(C1 .* alpha - X);
    X1 = alpha - A1 .* D_alpha;

    A2 = 2 * aCoef * rand(NP, NG) - aCoef;
    C2 = 2 * rand(NP, NG);
    D_beta = abs(C2 .* beta - X);
    X2 = beta - A2 .* D_beta;

    A3 = 2 * aCoef * rand(NP, NG) - aCoef;
    C3 = 2 * rand(NP, NG);
    D_delta = abs(C3 .* delta - X);
    X3 = delta - A3 .* D_delta;

    X = (X1 + X2 + X3) / 3;
    X = min(hi, max(lo, X));
    X = ed_repair_population(X, Pd, Pmin_eff, Pmax_eff);

    F = ed_fitness_population(X, a, b, c);
    nEvals = nEvals + size(X, 1);

    [sortedF, ord] = sort(F, 'ascend');
    cand = [alpha; beta; delta; X(ord(1:min(3,NP)), :)];
    candF = [alphaF; betaF; deltaF; sortedF(1:min(3,NP))];
    [candF, cOrd] = sort(candF, 'ascend');
    cand = cand(cOrd, :);

    alpha = cand(1, :); alphaF = candF(1);
    beta  = cand(2, :); betaF  = candF(2);
    delta = cand(3, :); deltaF = candF(3);

    hist(it) = alphaF;
end

P_opt = alpha(:);

end
