function results = ed_run_experiment(config)
%ED_RUN_EXPERIMENT Multi-trial comparison driver for all seven Economic
%Dispatch methods (VAM-MODI, NWC-MODI, PSO, ABC, GWO, ACO, BA).
%
%   results = ED_RUN_EXPERIMENT(config)
%
%   Experimental design (as requested): TWO sample designs are produced
%   from the same set of runs so both can feed the statistical tests in
%   ed_stat_* :
%     (A) Per-hour design (n = 24): for each method, the 24 hourly costs
%         are AVERAGED ACROSS TRIALS (mean over trials, per hour), giving
%         one 24-length paired sample per method -- hour 1 of method X is
%         compared against hour 1 of method Y, etc.
%     (B) Multi-run design (n = N_TRIALS, 30-50 as requested): for each
%         method, the TOTAL DAILY COST of each independent trial is one
%         sample. Trial r uses the SAME (slightly perturbed) load
%         scenario for every method that trial -- so design (B) is also a
%         valid PAIRED design (paired by trial index / load scenario),
%         which is what paired t-test / Wilcoxon / Friedman need.
%
%   Fairness: within a given trial r, every method solves the exact same
%   perturbed 24-hour load profile (perturbation is reproducible from a
%   dedicated RNG stream keyed only on the trial index, independent of
%   any method's own randomness). Stochastic methods (PSO/ABC/GWO/ACO/BA)
%   additionally get their own independent RNG stream per (trial, hour),
%   keyed on config.methods{...} trial-level opts.seed = r.
%
%   config fields (all optional, sensible defaults applied):
%     methods           cellstr of method names to run
%                        (default: all seven, in comparison order)
%     N_TRIALS          default trial count (default 30)
%     trialsOverride    struct keyed by ed_field_name(method) -> integer,
%                        overrides N_TRIALS for specific (typically slow,
%                        transportation-based) methods, e.g.
%                        struct('VAM_MODI', 5, 'NWC_MODI', 5)
%     loadPerturbFrac   std-dev of the per-hour multiplicative Gaussian
%                        load perturbation applied per trial (default 0.01
%                        = 1%), clipped to +/-3 std for safety. When the
%                        active systemFn returns a commitMask, the
%                        perturbed load is ADDITIONALLY clipped, per hour,
%                        into that hour's committed-unit [sum(Pmin),
%                        sum(Pmax)] band (see the commitMask branch below)
%                        so trials never become infeasible purely because a
%                        tight-margin hour's published commitment schedule
%                        cannot supply the perturbed load -- this has no
%                        effect on ed_system_data.m (commitMask always []
%                        there, so every unit is always "committed").
%     methodOpts        struct keyed by ed_field_name(method) -> opts
%                        struct passed to that ed_method_* function
%                        (population sizes, iteration budgets, ...)
%     verbose           print per-trial progress (default true)
%     systemFn          function handle returning either
%                        [unit_data, load_demand] (2 outputs, e.g. the
%                        default @ed_system_data, the original 42-unit
%                        system) or [unit_data, load_demand, commitMask]
%                        (3 outputs, e.g. @ed_system_data_10unit /
%                        @ed_system_data_110unit -- unit-commitment
%                        benchmark systems transcribed from Orero & Irving
%                        1997, added in response to a reviewer request for
%                        additional benchmark systems beyond the paper's
%                        own 42-unit case). Which case applies is detected
%                        automatically via nargout(systemFn), so existing
%                        callers that never set this (getting the default
%                        @ed_system_data) see no change in behaviour.
%                        commitMask (NG x NT logical), when returned, is
%                        forwarded to every ed_method_*.m call -- see
%                        ed_run_horizon.m for what it does.
%
%   Evaluation-budget / ramp-binding bookkeeping (added in response to a
%   reviewer request to audit fairness across metaheuristics and to
%   quantify how often ramp constraints actually bind): every ed_method_*
%   call now returns R.total_func_evals (fitness evaluations for the five
%   metaheuristics, MODI pivots for VAM-MODI/NWC-MODI -- see
%   ed_run_horizon.m) and R.ramp_binding_lower_total / R.ramp_binding_
%   upper_total (count of units whose ramp-down/ramp-up limit was actually
%   binding, summed over the 24-hour horizon -- method-independent for a
%   given trial's load scenario, since ramp limits only depend on
%   unit_data and the load profile, not on the solver). Both are recorded
%   per (method, trial) below.
%
%   results fields:
%     methods, N_TRIALS_used (struct), CostDaily (struct: vector per
%     method, one total daily cost per successful trial), CostHourlyAllTrials
%     (struct: N_TRIALS x 24), CostHourlyMeanOverTrials (struct: 1x24),
%     runtimeSec (struct: vector per method), failedTrials (struct: list
%     of trial indices that raised an infeasibility error and were
%     skipped), unit_data, load_demand (baseline, unperturbed),
%     funcEvalsPerTrial (struct: vector per method, one total_func_evals
%     per successful trial), meanFuncEvals (struct: scalar mean per
%     method), rampBindingLowerTotalPerTrial / rampBindingUpperTotalPerTrial
%     (struct: vector per method), meanRampBindingLower / meanRampBindingUpper
%     (struct: scalar mean per method).

if nargin < 1, config = struct(); end

systemFn = ed_getopt(config, 'systemFn', @ed_system_data);
if nargout(systemFn) >= 3
    [unit_data, load_demand, commitMask] = systemFn();
else
    [unit_data, load_demand] = systemFn();
    commitMask = [];
end
% Force load_demand to a column vector regardless of what systemFn returned.
% Defensive fix: a systemFn that returns load_demand as a ROW vector combines
% with the COLUMN-shaped per-trial perturbation below (pert = ... randn(NT,1))
% via .* , which silently broadcasts (implicit expansion) into an NTxNT
% matrix instead of raising a dimension-mismatch error -- corrupting every
% hour's perturbed load without any visible error until ed_check_feasibility
% fails deep inside the solver. Discovered via ed_system_data_10unit.m /
% ed_system_data_110unit.m originally returning a row vector; fixed at the
% source there too, but this guard makes the whole pipeline robust to the
% same mistake in any future systemFn.
load_demand = load_demand(:);
NT = length(load_demand);

methods = ed_getopt(config, 'methods', {'VAM-MODI','NWC-MODI','PSO','ABC','GWO','ACO','BA'});
N_TRIALS_default = ed_getopt(config, 'N_TRIALS', 30);
trialsOverride = ed_getopt(config, 'trialsOverride', struct());
loadPerturbFrac = ed_getopt(config, 'loadPerturbFrac', 0.01);
methodOpts = ed_getopt(config, 'methodOpts', struct());
verbose = ed_getopt(config, 'verbose', true);

% Guard against a genuine footgun: methodOpts must be keyed by
% ed_field_name(methodName) (e.g. 'VAM_MODI', underscore), NOT the
% display name used everywhere else in config (e.g. config.methods,
% tostCostPairs -- 'VAM-MODI', hyphen). Octave's struct() function
% silently accepts a hyphenated field name (unlike MATLAB, which errors),
% so config.methodOpts = struct('VAM-MODI', struct(...)) builds without
% complaint but is then never found by isfield(methodOpts, 'VAM_MODI')
% below -- the override is silently ignored and that method quietly runs
% on its function's hard-coded defaults instead. This was hit for real
% while building main_experiment_110unit.m: VAM-MODI/NWC-MODI's intended
% genBlockMW_default/genBlockMW_fine/demandBlockMW overrides were silently
% dropped, leaving the 42-unit-scale default block sizes active on a
% 109-unit system and making a single trial take an impractically long
% time. Warn (don't error) so a legitimate methodOpts field for some
% other purpose is never blocked.
methodOptFields = fieldnames(methodOpts);
for mofi = 1:numel(methodOptFields)
    if ~any(strcmp(methodOptFields{mofi}, cellfun(@ed_field_name, methods, 'UniformOutput', false)))
        warning('ed_run_experiment:methodOptsKeyMismatch', ...
            ['config.methodOpts has a field ''%s'' that does not match ed_field_name(...) ' ...
             'of any requested method -- likely a hyphen-vs-underscore mismatch (use ' ...
             '''%s'' style, not the hyphenated display name); this override will be IGNORED.'], ...
            methodOptFields{mofi}, strrep(methodOptFields{mofi}, '-', '_'));
    end
end

results.methods = methods;
results.unit_data = unit_data;
results.load_demand = load_demand;
results.commitMask = commitMask;

% Per-hour committed-capacity band, used below to keep the perturbed load
% feasible for unit-commitment benchmark systems (commitMask non-empty).
% ed_system_data.m's 42-unit system has every unit committed every hour, so
% commitMask is [] there and none of this runs -- behaviour for that system
% is completely unchanged from before commitMask existed.
if ~isempty(commitMask)
    Pmin_full = unit_data(:,4);
    Pmax_full = unit_data(:,5);
    sumPmaxPerHour = nan(NT, 1);
    sumPminPerHour = nan(NT, 1);
    for t = 1:NT
        onIdx = commitMask(:, t);
        sumPmaxPerHour(t) = sum(Pmax_full(onIdx));
        sumPminPerHour(t) = sum(Pmin_full(onIdx));
    end
end

for mi = 1:numel(methods)
    methodName = methods{mi};
    fieldName = ed_field_name(methodName);

    if isfield(trialsOverride, fieldName)
        nTrials = trialsOverride.(fieldName);
    else
        nTrials = N_TRIALS_default;
    end
    results.N_TRIALS_used.(fieldName) = nTrials;

    if isfield(methodOpts, fieldName)
        baseOpts = methodOpts.(fieldName);
    else
        baseOpts = struct();
    end

    fn = ed_method_fn(methodName);

    costHourly = nan(nTrials, NT);
    runtimeSec = nan(nTrials, 1);
    funcEvals = nan(nTrials, 1);
    rampBindLo = nan(nTrials, 1);
    rampBindHi = nan(nTrials, 1);
    failed = [];

    for r = 1:nTrials
        % Trial-level load perturbation: identical across every method in
        % this trial (dedicated RNG stream, independent of method RNGs).
        rng(900000 + r);
        pert = 1 + loadPerturbFrac * randn(NT, 1);
        pert = min(1 + 3*loadPerturbFrac, max(1 - 3*loadPerturbFrac, pert));
        load_trial = load_demand .* pert;

        if ~isempty(commitMask)
            % Clip each hour's perturbed load into that hour's committed-unit
            % capacity band (with a small safety buffer, so the equality
            % constraint never sits exactly on the boundary). Needed because
            % unit-commitment benchmark systems can have hours with very
            % little committed reserve margin under their PUBLISHED
            % commitment schedule -- e.g. ed_system_data_10unit.m has only
            % ~2 MW of spare committed capacity at hour 7 (load 1398 MW vs.
            % committed sum(Pmax) 1400 MW) -- where even a modest symmetric
            % Gaussian load perturbation would push some trials outside what
            % that hour's committed units can supply, for EVERY method
            % identically (this is a property of the fixed commitment
            % schedule, not a solver bug -- see the "insufficient capacity" /
            % "power balance violated" errors this used to raise before this
            % clip existed). A uniform, much-smaller loadPerturbFrac was
            % considered and rejected: it would fix hour 7 only by making
            % the perturbation negligible at every OTHER hour too (most
            % hours of both new Orero & Irving systems have 50-300+ MW of
            % headroom), so per-hour clipping is used instead to preserve
            % realistic trial-to-trial variability everywhere the committed
            % schedule actually allows it.
            for t = 1:NT
                margin_t = sumPmaxPerHour(t) - sumPminPerHour(t);
                buf = max(0, min(0.001 * sumPmaxPerHour(t), 0.1 * margin_t));
                lo = sumPminPerHour(t) + buf;
                hi = sumPmaxPerHour(t) - buf;
                if lo > hi
                    mid = 0.5 * (sumPminPerHour(t) + sumPmaxPerHour(t));
                    lo = mid; hi = mid;
                end
                load_trial(t) = min(hi, max(lo, load_trial(t)));
            end
        end

        opts = baseOpts;
        opts.seed = r;

        try
            tStart = tic;
            R = fn(unit_data, load_trial, opts, commitMask);
            runtimeSec(r) = toc(tStart);
            costHourly(r, :) = R.Cost_total;
            if isfield(R, 'total_func_evals')
                funcEvals(r) = R.total_func_evals;
            end
            if isfield(R, 'ramp_binding_lower_total')
                rampBindLo(r) = R.ramp_binding_lower_total;
                rampBindHi(r) = R.ramp_binding_upper_total;
            end
        catch ME
            failed(end+1) = r; %#ok<AGROW>
            if verbose
                fprintf('  [%s] trial %d/%d FAILED: %s\n', methodName, r, nTrials, ME.message);
            end
        end

        if verbose
            fprintf('[%s] trial %d/%d done (%.2fs)\n', methodName, r, nTrials, runtimeSec(r));
        end
    end

    okRows = ~any(isnan(costHourly), 2);

    results.CostHourlyAllTrials.(fieldName) = costHourly(okRows, :);
    results.CostHourlyMeanOverTrials.(fieldName) = mean(costHourly(okRows, :), 1);
    results.CostDaily.(fieldName) = sum(costHourly(okRows, :), 2);
    results.runtimeSec.(fieldName) = runtimeSec(okRows);
    results.failedTrials.(fieldName) = failed;
    % Original trial numbers (1..nTrials) that succeeded, in order. Needed
    % because trialsOverride can give methods different trial counts, and
    % individual trials can fail independently per method -- design (B)
    % below is only validly "paired by trial" (same load scenario) when
    % samples are matched by this index, not by row position.
    results.trialIndex.(fieldName) = find(okRows);

    results.funcEvalsPerTrial.(fieldName) = funcEvals(okRows);
    results.meanFuncEvals.(fieldName) = mean(funcEvals(okRows));
    results.rampBindingLowerTotalPerTrial.(fieldName) = rampBindLo(okRows);
    results.rampBindingUpperTotalPerTrial.(fieldName) = rampBindHi(okRows);
    results.meanRampBindingLower.(fieldName) = mean(rampBindLo(okRows));
    results.meanRampBindingUpper.(fieldName) = mean(rampBindHi(okRows));
end

end
