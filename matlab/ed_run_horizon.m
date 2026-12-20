function R = ed_run_horizon(method_name, unit_data, load_demand, opts, solver_fn, commitMask)
%ED_RUN_HORIZON Shared 24-hour Economic Dispatch driver used by ALL seven
%methods (VAM-MODI, NWC-MODI, PSO, ABC, GWO, ACO, BA).
%
%   R = ED_RUN_HORIZON(method_name, unit_data, load_demand, opts, solver_fn, commitMask)
%
%   solver_fn is a function handle with signature:
%       [P_opt, hist, nWork] = solver_fn(a, b, c, Pmin_eff, Pmax_eff, Pd, opts, t)
%   which only has to solve a SINGLE hour's Economic Dispatch problem
%   (minimize sum(a+b*P+c*P^2) subject to sum(P)=Pd, Pmin_eff<=P<=Pmax_eff).
%   'hist' is an optional convergence-history column vector; it is only
%   kept for hour 1 (matches the "Hour-1 convergence curve" behaviour of
%   the original scripts) and may be returned as [] by methods that do
%   not track one. 'nWork' is a per-hour WORK-UNIT count: for the five
%   population-based metaheuristics this is the number of fitness
%   (objective) evaluations actually performed that hour; for the two
%   transportation-based methods (VAM-MODI, NWC-MODI) this is the number
%   of MODI pivots performed that hour, i.e. the natural equivalent unit
%   of computational work for a pivoting method that never evaluates a
%   population-based "fitness function" at all. nWork is added purely for
%   FAIRNESS AUDITING (a reviewer point: population*iterations alone is
%   not a fair proxy for how much work a metaheuristic actually does per
%   hour, since e.g. ABC evaluates its whole population TWICE per
%   iteration -- employed + onlooker phases -- while PSO/GWO/ACO/BA only
%   evaluate it once) -- see ed_hyperparameter_table.m for the theoretical
%   budget these measured counts should be checked against.
%
%   commitMask (optional, NG x NT logical/0-1, default: all-ones i.e. every
%   unit committed every hour, which reproduces the exact old behaviour of
%   this function): added so this same driver also supports UNIT
%   COMMITMENT benchmark systems (e.g. ed_system_data_10unit.m /
%   ed_system_data_110unit.m, transcribed from Orero & Irving 1997) where
%   not every unit is available every hour. At hour t, ONLY the units with
%   commitMask(:,t)==true participate in that hour's Economic Dispatch
%   sub-problem: a,b,c,Pmin,Pmax,RampUp,RampDown are sliced down to just
%   the committed rows before ed_ramp_limits/solver_fn/ed_total_cost are
%   called, and the resulting dispatch is scattered back into the
%   corresponding rows of the full NG x NT P_result (uncommitted rows stay
%   0 for that hour). This is NOT the same as fixing an uncommitted unit's
%   power at 0 inside the normal fixed-size cost formula -- that would
%   incorrectly still charge its fixed cost term 'a' every hour regardless
%   of on/off status. Excluding it from the slice entirely is the correct
%   economic-dispatch-given-a-fixed-commitment-schedule model, matching
%   how the source paper itself separates unit commitment from economic
%   dispatch. Every ed_method_*.m's own solver_fn is dimension-agnostic
%   (NG is recomputed from length(a) inside each local_solve_hour), so no
%   changes were needed to any solver itself -- only this loop needed to
%   do the slicing.
%
%   Factoring this loop out once guarantees every method faces the exact
%   same per-hour ramp limits, feasibility checks and edge cases (e.g. the
%   trivial Pd_inc<=0 hour), so comparisons between methods are not
%   confounded by inconsistent bookkeeping.
%
%   R fields: method, P_result (NG x NT, 0 in any (unit,hour) cell where
%   that unit was not committed), Cost_total (1 x NT, /1000 as in the
%   original benchmark convention, computed only over that hour's
%   committed units), lambda_arr, status_text, hour1_history, runtime_sec,
%   total_func_evals (sum of nWork over all NT hours -- for VAM-MODI/
%   NWC-MODI this is total MODI pivots, NOT fitness evaluations; see
%   nWork above), func_evals_per_hour (1 x NT),
%   ramp_binding_lower_per_hour / ramp_binding_upper_per_hour (1 x NT,
%   count of COMMITTED units whose ramp-down / ramp-up limit is actually
%   binding that hour -- see ed_ramp_limits.m), ramp_binding_lower_total /
%   ramp_binding_upper_total (summed over the horizon), n_hours_normal /
%   n_hours_ramp_relaxed (counts of the two ed_ramp_limits.m status values
%   over the horizon), n_committed_per_hour (1 x NT, number of committed
%   units each hour -- always NG when commitMask is the default all-ones).

NG = size(unit_data, 1);
NT = length(load_demand);

a    = unit_data(:,1);
b    = unit_data(:,2);
c    = unit_data(:,3);
Pmin = unit_data(:,4);
Pmax = unit_data(:,5);
RU   = unit_data(:,6);
RD   = unit_data(:,7);

if nargin < 6 || isempty(commitMask)
    commitMask = true(NG, NT);
end

P_result    = zeros(NG, NT);
CostByUnit  = zeros(NG, NT);
Cost_total  = zeros(1, NT);
lambda_arr  = zeros(1, NT);
status_text = cell(NT, 1);
hour1_history = [];

func_evals_per_hour        = zeros(1, NT);
ramp_binding_lower_per_hour = zeros(1, NT);
ramp_binding_upper_per_hour = zeros(1, NT);
n_hours_normal        = 0;
n_hours_ramp_relaxed  = 0;
n_committed_per_hour  = zeros(1, NT);

tStart = tic;

for t = 1:NT
    Pd = load_demand(t);

    idxOn = find(commitMask(:, t));
    n_committed_per_hour(t) = numel(idxOn);
    if isempty(idxOn)
        error('ed_run_horizon:noCommittedUnits', ...
            '[%s] Hour %d: commitMask marks zero units committed.', method_name, t);
    end

    a_t = a(idxOn); b_t = b(idxOn); c_t = c(idxOn);
    Pmin_t = Pmin(idxOn); Pmax_t = Pmax(idxOn);
    RU_t = RU(idxOn); RD_t = RD(idxOn);

    if t == 1
        % The pre-horizon dispatch is an input assumption. Preserve the
        % historical midpoint default, but permit an explicitly supplied
        % full-system vector for auditable P(0) sensitivity runs.
        if isfield(opts,'initialP0') && ~isempty(opts.initialP0)
            p0_full = opts.initialP0(:);
            if numel(p0_full) ~= NG
                error('ed_run_horizon:badInitialP0', ...
                    'opts.initialP0 must contain one value per system unit.');
            end
            P_prev_t = p0_full(idxOn);
        else
            P_prev_t = (Pmin_t + Pmax_t) / 2;
        end
    else
        % 0 for any unit not committed last hour (P_result defaults to 0
        % there) -- harmless whenever RampUp/RampDown make the ramp band
        % resolve to the full [Pmin,Pmax] box regardless of P_prev (true
        % for RampUp=RampDown=Pmax, as used by the commitMask-driven
        % benchmark systems; see e.g. ed_system_data_10unit.m's header).
        % For a system with genuine ramp limits AND commitment gaps, a
        % unit's true "just started up" P_prev should really be its own
        % Pmin, not 0 -- not needed by any benchmark shipped here, so not
        % implemented, but worth revisiting before adding one that has both.
        P_prev_t = P_result(idxOn, t-1);
    end

    [Pmin_eff_t, Pmax_eff_t, status_t, nBindLo, nBindHi] = ed_ramp_limits(Pmin_t, Pmax_t, P_prev_t, RU_t, RD_t, Pd);
    status_text{t} = status_t;
    ramp_binding_lower_per_hour(t) = nBindLo;
    ramp_binding_upper_per_hour(t) = nBindHi;
    if strcmp(status_t, 'Ramp relaxed')
        n_hours_ramp_relaxed = n_hours_ramp_relaxed + 1;
    else
        n_hours_normal = n_hours_normal + 1;
    end

    Pd_inc = Pd - sum(Pmin_eff_t);
    if Pd_inc < -1e-6
        error('ed_run_horizon:infeasible', ...
            '[%s] Hour %d infeasible: load below sum(Pmin_eff) of committed units.', method_name, t);
    end

    if Pd_inc <= 1e-8
        P_opt_t = Pmin_eff_t;
        hist_t = 0;
        nWork_t = 0;
    else
        [P_opt_t, hist_t, nWork_t] = solver_fn(a_t, b_t, c_t, Pmin_eff_t, Pmax_eff_t, Pd, opts, t);
    end
    func_evals_per_hour(t) = nWork_t;

    P_opt_t = ed_rebalance(P_opt_t, Pd, Pmin_eff_t, Pmax_eff_t);
    P_opt_t = min(Pmax_eff_t, max(Pmin_eff_t, P_opt_t));

    ed_check_feasibility(P_opt_t, Pd, Pmin_eff_t, Pmax_eff_t, t);

    P_result(idxOn, t) = P_opt_t;
    CostByUnit(idxOn, t) = ed_quad_cost(a_t, b_t, c_t, P_opt_t);
    Cost_total(t) = sum(CostByUnit(:, t));
    lambda_arr(t) = ed_estimate_lambda(b_t, c_t, P_opt_t, Pmin_eff_t, Pmax_eff_t);

    if t == 1
        hour1_history = hist_t;
    end
end

R.method        = method_name;
R.P_result      = P_result;
R.CostByUnit    = CostByUnit;
R.Cost_total    = Cost_total;
R.lambda_arr    = lambda_arr;
R.status_text   = status_text;
R.hour1_history = hour1_history;
R.runtime_sec   = toc(tStart);

R.func_evals_per_hour         = func_evals_per_hour;
R.total_func_evals            = sum(func_evals_per_hour);
R.ramp_binding_lower_per_hour = ramp_binding_lower_per_hour;
R.ramp_binding_upper_per_hour = ramp_binding_upper_per_hour;
R.ramp_binding_lower_total    = sum(ramp_binding_lower_per_hour);
R.ramp_binding_upper_total    = sum(ramp_binding_upper_per_hour);
R.n_hours_normal        = n_hours_normal;
R.n_hours_ramp_relaxed  = n_hours_ramp_relaxed;
R.n_committed_per_hour  = n_committed_per_hour;

end
