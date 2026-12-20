function R = ed_method_aco(unit_data, load_demand, opts, commitMask)
%ED_METHOD_ACO Economic Dispatch solved per-hour by continuous Ant Colony
%Optimization (ACOR, Socha & Dorigo 2008) directly on the 42-dimensional
%continuous dispatch vector, with the same equality-constraint repair
%(ed_repair_population / ed_rebalance) used by PSO, ABC and GWO so all
%five metaheuristics are compared on equal footing. Run on the shared
%ed_run_horizon driver.
%
%   ACOR keeps a sorted "solution archive" of the aroSize best dispatch
%   vectors found so far (instead of pheromone on a discretized graph, as
%   classical ACO does -- ACOR is the standard continuous-domain
%   generalization). Each archive member l is a Gaussian kernel; better
%   ranked members get more weight:
%       w_l = 1/(q*aroSize*sqrt(2*pi)) * exp(-(l-1)^2 / (2*q^2*aroSize^2))
%   Every new ant picks ONE kernel l by roulette-wheel selection on the
%   normalized weights, then samples its new position dimension-by-
%   dimension from a Gaussian centred on archive(l,:) with standard
%   deviation xi * (mean absolute distance from archive(l,:) to the rest
%   of the archive along that dimension) -- so the search radius shrinks
%   naturally as the archive converges. New ants are merged with the
%   archive and truncated back to the best aroSize each iteration.
%
%   Reproducibility: each (trial, hour) draws its own RNG stream from
%   opts.seed (default 0) combined with the hour index, via rng().
%
%   Fitness-evaluation counting: local_solve_hour returns a 3rd output,
%   nEvals, counting every row passed through ed_fitness_population this
%   hour (aroSize evals to seed the initial archive, then NP new-ant evals
%   per iteration -- the archive members carried over each round are NOT
%   re-evaluated, since ArchF already holds their fitness). Added in
%   response to a reviewer request to audit evaluation-budget fairness
%   across the five metaheuristics: at the shared NP=40/aroSize=40/
%   maxIter=150 defaults this gives ACO an FE budget per hour
%   (40+40*150=6,040) matching PSO/GWO/BA, and roughly HALF of ABC's
%   (which evaluates its population twice per iteration).

if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

NP      = ed_getopt(opts, 'acoNP', 40);      % new ants per iteration
aroSize = ed_getopt(opts, 'acoArchive', 40); % solution archive size (k)
maxIter = ed_getopt(opts, 'acoMaxIter', 150);
q       = ed_getopt(opts, 'acoQ', 0.5);      % locality of search (smaller = greedier)
xi      = ed_getopt(opts, 'acoXi', 0.85);    % convergence speed (pheromone evaporation analogue)
seed    = ed_getopt(opts, 'seed', 0);

R = ed_run_horizon('ACO', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd,NP,aroSize,maxIter,q,xi,seed,t), commitMask);

end

function [P_opt, hist, nEvals] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, ...
    NP, aroSize, maxIter, q, xi, seed, t)

rng(seed * 100000 + t);

NG = length(a);
lo = Pmin_eff(:).';
hi = Pmax_eff(:).';

% ---- Initial archive: aroSize random feasible solutions, ranked ----
Arch = ed_init_population(aroSize, Pmin_eff, Pmax_eff, Pd);
ArchF = ed_fitness_population(Arch, a, b, c);
nEvals = size(Arch, 1);
[ArchF, ord] = sort(ArchF, 'ascend');
Arch = Arch(ord, :);

% ---- Rank weights (fixed for the whole run: depend only on rank, q, k) ----
l = (1:aroSize).';
w = (1 / (q * aroSize * sqrt(2*pi))) * exp(-((l - 1).^2) / (2 * q^2 * aroSize^2));
probs = w / sum(w);
cumProbs = cumsum(probs);

hist = zeros(maxIter, 1);

for it = 1:maxIter

    % ---- Sample NP new ants ----
    rSel = rand(NP, 1);
    kernelIdx = zeros(NP, 1);
    for s = 1:NP
        idx = find(cumProbs >= rSel(s), 1, 'first');
        if isempty(idx), idx = aroSize; end
        kernelIdx(s) = idx;
    end

    newX = zeros(NP, NG);
    for s = 1:NP
        lsel = kernelIdx(s);
        % Per-dimension search radius: xi * mean absolute distance from
        % this kernel to every other archive member, along that dimension.
        sigma = xi * sum(abs(Arch - Arch(lsel, :)), 1) / max(1, aroSize - 1);
        newX(s, :) = Arch(lsel, :) + sigma .* randn(1, NG);
    end

    newX = min(hi, max(lo, newX));
    newX = ed_repair_population(newX, Pd, Pmin_eff, Pmax_eff);
    newF = ed_fitness_population(newX, a, b, c);
    nEvals = nEvals + size(newX, 1);

    % ---- Merge archive + new ants, truncate to best aroSize ----
    combX = [Arch; newX];
    combF = [ArchF; newF];
    [combF, ord] = sort(combF, 'ascend');
    combX = combX(ord, :);

    Arch = combX(1:aroSize, :);
    ArchF = combF(1:aroSize);

    hist(it) = ArchF(1);
end

P_opt = Arch(1, :).';

end
