function R = ed_method_pso(unit_data, load_demand, opts, commitMask)
%ED_METHOD_PSO Economic Dispatch solved per-hour by Particle Swarm
%Optimization directly on the 42-dimensional continuous dispatch vector
%(no transportation reformulation), with the equality constraint
%sum(P)=Pd enforced by repairing every candidate via ed_repair_population
%(same principled projection ed_rebalance already uses to clean up the
%transportation-based methods). Run on the shared ed_run_horizon driver
%for a like-for-like comparison against VAM-MODI / NWC-MODI / Interval
%Halving / ABC / GWO.
%
%   Reproducibility: each (trial, hour) draws its own RNG stream from
%   opts.seed (default 0) combined with the hour index, via rng(), so
%   repeated experiment trials are independent but a given trial is fully
%   reproducible.
%
%   Fitness-evaluation counting: local_solve_hour now returns a 3rd
%   output, nEvals, counting every row actually passed through
%   ed_fitness_population this hour (1 initial batch of NP + 1 batch of NP
%   per iteration = NP*(1+maxIter) at the shared defaults) -- summed by
%   ed_run_horizon.m into R.total_func_evals, added in response to a
%   reviewer request to audit evaluation-budget fairness across the five
%   metaheuristics rather than assume population*iterations alone is
%   comparable across methods with structurally different per-iteration
%   evaluation patterns (see ed_method_abc.m, which evaluates twice as
%   many candidates per iteration).

if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

NP      = ed_getopt(opts, 'psoNP', 40);
maxIter = ed_getopt(opts, 'psoMaxIter', 150);
w0      = ed_getopt(opts, 'psoW0', 0.9);
w1      = ed_getopt(opts, 'psoW1', 0.4);
c1      = ed_getopt(opts, 'psoC1', 1.6);
c2      = ed_getopt(opts, 'psoC2', 1.6);
vFrac   = ed_getopt(opts, 'psoVFrac', 0.2);
seed    = ed_getopt(opts, 'seed', 0);

R = ed_run_horizon('PSO', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd,NP,maxIter,w0,w1,c1,c2,vFrac,seed,t), commitMask);

end

function [P_opt, hist, nEvals] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, ...
    NP, maxIter, w0, w1, c1, c2, vFrac, seed, t)

rng(seed * 100000 + t);

NG = length(a);
lo = Pmin_eff(:).';
hi = Pmax_eff(:).';
vmax = vFrac * (hi - lo);

X = ed_init_population(NP, Pmin_eff, Pmax_eff, Pd);
V = zeros(NP, NG);

F = ed_fitness_population(X, a, b, c);
nEvals = size(X, 1);
Pbest = X;
PbestF = F;
[gbestF, gidx] = min(F);
gbest = X(gidx, :);

hist = zeros(maxIter, 1);

for it = 1:maxIter
    if maxIter > 1
        w = w0 - (w0 - w1) * (it - 1) / (maxIter - 1);
    else
        w = w0;
    end

    r1 = rand(NP, NG);
    r2 = rand(NP, NG);

    V = w .* V + c1 .* r1 .* (Pbest - X) + c2 .* r2 .* (gbest - X); % gbest broadcasts (1xNG) against (NPxNG)
    V = max(-vmax, min(vmax, V));

    X = X + V;
    X = min(hi, max(lo, X));
    X = ed_repair_population(X, Pd, Pmin_eff, Pmax_eff);

    F = ed_fitness_population(X, a, b, c);
    nEvals = nEvals + size(X, 1);

    improved = F < PbestF;
    Pbest(improved, :) = X(improved, :);
    PbestF(improved) = F(improved);

    [curBestF, curIdx] = min(PbestF);
    if curBestF < gbestF
        gbestF = curBestF;
        gbest = Pbest(curIdx, :);
    end

    hist(it) = gbestF;
end

P_opt = gbest(:);

end
