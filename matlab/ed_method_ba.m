function R = ed_method_ba(unit_data, load_demand, opts, commitMask)
%ED_METHOD_BA Economic Dispatch solved per-hour by the (standard,
%Yang 2010) Bat Algorithm directly on the 42-dimensional continuous
%dispatch vector, with the same equality-constraint repair
%(ed_repair_population / ed_rebalance) used by PSO, ABC, GWO and ACO so
%all five metaheuristics are compared on equal footing. Run on the shared
%ed_run_horizon driver.
%
%   Each bat i has a position X_i, velocity V_i, an echolocation
%   frequency f_i drawn fresh each iteration in [fmin,fmax], a loudness
%   A_i (starts high, decays towards 0 as the bat "hones in" on prey) and
%   a pulse emission rate r_i (starts low, grows towards r0 as the search
%   progresses). Global-best-guided velocity update:
%       f_i = fmin + (fmax-fmin)*rand
%       V_i <- V_i + (X_i - X_best)*f_i
%       X_i <- X_i + V_i
%   then, with probability (1-r_i), a random local walk step is taken
%   instead around the current global best: X_new = X_best + eps*Abar,
%   Abar = mean loudness across the population. A candidate move is
%   accepted (and loudness/pulse-rate updated: A_i <- alpha*A_i,
%   r_i <- r0*(1-exp(-gamma*it))) only if it improves that bat's fitness
%   AND passes a rand < A_i loudness-acceptance test -- both hallmarks of
%   the standard BA and what keeps early exploration wide (loud, low
%   pulse rate) before narrowing to fine-grained exploitation (quiet,
%   high pulse rate) late in the run.
%
%   Elitism: the "current best" used to steer every bat's velocity is
%   tracked from ALL evaluated candidates each iteration, not only the
%   ones a given bat's own loudness/acceptance coin-flip happened to keep
%   (that stochastic accept/reject test is a real feature of BA -- it
%   preserves population diversity -- but naively coupling it to the
%   global-best bookkeeping too can throw away a genuinely better
%   candidate the moment it's found).
%
%   Step sizes (baVmaxFrac, baWalkFrac, both a fraction of each unit's
%   [Pmin,Pmax] box width) were tuned empirically against this 42-unit
%   system's ~130 MW average box width; the shipped defaults keep BA
%   competitive with PSO/ABC/GWO/ACO at the same NP=40, maxIter=150
%   budget on this problem (a few % of the analytical unconstrained
%   optimum, vs. tens of a percent under the un-tuned textbook defaults).
%
%   Reproducibility: each (trial, hour) draws its own RNG stream from
%   opts.seed (default 0) combined with the hour index, via rng().
%
%   Fitness-evaluation counting: local_solve_hour returns a 3rd output,
%   nEvals, counting every row passed through ed_fitness_population this
%   hour (1 initial batch of NP + 1 batch of NP per iteration =
%   NP*(1+maxIter) at the shared defaults, identical in form to PSO/GWO/
%   ACO). Added in response to a reviewer request to audit evaluation-
%   budget fairness across the five metaheuristics (see ed_method_abc.m,
%   which evaluates twice as many candidates per iteration as PSO/GWO/
%   ACO/BA do).

if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

NP      = ed_getopt(opts, 'baNP', 40);
maxIter = ed_getopt(opts, 'baMaxIter', 150);
fmin    = ed_getopt(opts, 'baFmin', 0);
fmax    = ed_getopt(opts, 'baFmax', 2);
A0      = ed_getopt(opts, 'baA0', 1.0);   % initial loudness
r0      = ed_getopt(opts, 'baR0', 0.5);   % asymptotic (max) pulse rate
alpha   = ed_getopt(opts, 'baAlpha', 0.9); % loudness decay
gamma   = ed_getopt(opts, 'baGamma', 0.9); % pulse-rate growth
vmaxFrac = ed_getopt(opts, 'baVmaxFrac', 1.0); % velocity clamp, fraction of box width
walkFrac = ed_getopt(opts, 'baWalkFrac', 0.2); % local-walk step, fraction of box width
seed    = ed_getopt(opts, 'seed', 0);

R = ed_run_horizon('BA', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd,NP,maxIter,fmin,fmax,A0,r0,alpha,gamma,vmaxFrac,walkFrac,seed,t), commitMask);

end

function [P_opt, hist, nEvals] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, ...
    NP, maxIter, fmin, fmax, A0, r0, alpha, gamma, vmaxFrac, walkFrac, seed, t)

rng(seed * 100000 + t);

NG = length(a);
lo = Pmin_eff(:).';
hi = Pmax_eff(:).';
vmax = vmaxFrac * (hi - lo);

X = ed_init_population(NP, Pmin_eff, Pmax_eff, Pd);
V = zeros(NP, NG);
F = ed_fitness_population(X, a, b, c);
nEvals = size(X, 1);

A = A0 * (0.5 + 0.5 * rand(NP, 1)); % per-bat initial loudness in [0.5*A0, A0]
rPulse = r0 * rand(NP, 1);          % per-bat initial pulse rate in [0, r0]

[bestF, bestIdx] = min(F);
best = X(bestIdx, :);

hist = zeros(maxIter, 1);

for it = 1:maxIter
    freq = fmin + (fmax - fmin) * rand(NP, 1);

    V = V + (X - best) .* freq;
    V = max(-vmax, min(vmax, V));
    Xcand = X + V;

    % Local random-walk step around the current best, for bats that fail
    % their pulse-rate test this iteration (standard BA: exploitation
    % kicks in once a bat's pulse rate has grown, i.e. it is confident it
    % is near prey).
    walk = rand(NP, 1) > rPulse;
    if any(walk)
        Abar = mean(A);
        Xcand(walk, :) = repmat(best, sum(walk), 1) + ...
            Abar * (2 * rand(sum(walk), NG) - 1) .* (hi - lo) * walkFrac;
    end

    Xcand = min(hi, max(lo, Xcand));
    Xcand = ed_repair_population(Xcand, Pd, Pmin_eff, Pmax_eff);
    Fcand = ed_fitness_population(Xcand, a, b, c);
    nEvals = nEvals + size(Xcand, 1);

    accept = (rand(NP, 1) < A) & (Fcand < F);
    X(accept, :) = Xcand(accept, :);
    F(accept) = Fcand(accept);
    A(accept) = alpha * A(accept);
    rPulse(accept) = r0 * (1 - exp(-gamma * it));

    % Elitist bookkeeping: the global best that guides every bat's
    % velocity must be the best solution ever EVALUATED, not just the
    % best currently held by some bat -- the per-bat loudness/acceptance
    % coin-flip above is deliberately stochastic (a defining feature of
    % BA that keeps population diversity), so a genuinely better candidate
    % can be proposed and evaluated yet rejected for that bat's own
    % position without this bookkeeping ever losing track of it.
    [curBestFAcc, curIdx] = min(F);
    if curBestFAcc < bestF
        bestF = curBestFAcc;
        best = X(curIdx, :);
    end
    [curBestFCand, candIdx] = min(Fcand);
    if curBestFCand < bestF
        bestF = curBestFCand;
        best = Xcand(candIdx, :);
    end

    hist(it) = bestF;
end

P_opt = best(:);

end
