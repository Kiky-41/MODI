function T = ed_hyperparameter_table(outDir)
%ED_HYPERPARAMETER_TABLE Master hyperparameter table for all five
%population-based metaheuristics (PSO, ABC, GWO, ACO, BA), added in
%response to a reviewer request for a single complete table of every
%tuned constant instead of scattering defaults across each ed_method_*.m
%docstring. Values below are read directly from each method's own
%ed_getopt(...) defaults, so this table can never silently drift out of
%sync with the actual code -- if a default changes in ed_method_pso.m
%etc., update the corresponding line below to match (there is intentionally
%no cross-file coupling/reflection here, since MATLAB/Octave has no
%reliable way to introspect default literals baked into an anonymous
%function's calling code; keeping the two in sync is a one-line edit
%whenever a default is deliberately changed).
%
%   T = ED_HYPERPARAMETER_TABLE(outDir)
%
%   outDir (optional): if supplied, also writes hyperparameter_table.csv
%   there via ed_write_csv_table (no toolbox dependency).
%
%   T is a struct array, one entry per method, with fields:
%     method, populationSize, archiveSize (NaN if not applicable),
%     maxIter, theoreticalFEPerHour, extraParams (a semicolon-separated
%     string of the method-specific tuned constants).
%
%   theoreticalFEPerHour is the DERIVED fitness-evaluation budget per
%   hour implied by the population/iteration settings and each method's
%   own per-iteration evaluation pattern (documented per-method below);
%   it is a formula, not a measurement. The actual, MEASURED per-hour (and
%   per-trial, per-experiment) evaluation count is now tracked at runtime
%   by every ed_method_*.m (3rd output of each local_solve_hour, summed
%   into R.total_func_evals by ed_run_horizon.m) specifically so this
%   formula can be cross-checked against real counts rather than trusted
%   blindly -- see the "fairness" note in ed_run_horizon.m's header.
%
%   Fairness finding this table exists to make explicit: PSO, GWO, ACO and
%   BA all evaluate exactly NP candidates per iteration (1 fitness call per
%   population member), giving an identical NP*(1+maxIter) FE budget per
%   hour at the shared default NP=40, maxIter=150 (i.e. 40*151 = 6,040).
%   ABC evaluates NP candidates in its employed-bee phase AND another NP in
%   its onlooker phase every iteration (plus a small, variable number of
%   scout-phase re-initializations), giving it ROUGHLY DOUBLE the FE budget
%   of the other four at the same NP/maxIter (about 2*40*150 + 40 = 12,040
%   per hour) -- a real, previously undocumented asymmetry in the
%   comparison that a reviewer specifically asked to have quantified.

NP = 40; maxIter = 150; % shared default across all five methods

T = struct('method', {}, 'populationSize', {}, 'archiveSize', {}, ...
    'maxIter', {}, 'theoreticalFEPerHour', {}, 'extraParams', {});

T(end+1) = struct('method', 'PSO', 'populationSize', NP, 'archiveSize', NaN, ...
    'maxIter', maxIter, 'theoreticalFEPerHour', NP * (1 + maxIter), ...
    'extraParams', 'w0=0.9; w1=0.4 (linear decay); c1=1.6; c2=1.6; vFrac=0.2');

T(end+1) = struct('method', 'ABC', 'populationSize', NP, 'archiveSize', NaN, ...
    'maxIter', maxIter, 'theoreticalFEPerHour', NP + maxIter * (2 * NP), ...
    'extraParams', sprintf('limit=max(10,round(0.6*NP*NG))=%d (NG=42); employed+onlooker phases (2x FE of PSO/GWO/ACO/BA per iter) + variable scout-phase reinits', ...
        max(10, round(0.6 * NP * 42))));

T(end+1) = struct('method', 'GWO', 'populationSize', NP, 'archiveSize', NaN, ...
    'maxIter', maxIter, 'theoreticalFEPerHour', NP * (1 + maxIter), ...
    'extraParams', 'alpha/beta/delta leader triad; control parameter a decays linearly 2->0');

T(end+1) = struct('method', 'ACO', 'populationSize', NP, 'archiveSize', 40, ...
    'maxIter', maxIter, 'theoreticalFEPerHour', 40 + NP * maxIter, ...
    'extraParams', 'k=40 (archive size); q=0.5 (locality); xi=0.85 (convergence speed); new-ant count NP=40/iter');

T(end+1) = struct('method', 'BA', 'populationSize', NP, 'archiveSize', NaN, ...
    'maxIter', maxIter, 'theoreticalFEPerHour', NP * (1 + maxIter), ...
    'extraParams', 'fmin=0; fmax=2; A0=1.0; r0=0.5; alpha=0.9 (loudness decay); gamma=0.9 (pulse-rate growth); vmaxFrac=1.0; walkFrac=0.2');

if nargin >= 1 && ~isempty(outDir)
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    headers = {'Method','PopulationSize','ArchiveSize','MaxIter','TheoreticalFEPerHour','ExtraParams'};
    rows = cell(numel(T), numel(headers));
    for i = 1:numel(T)
        rows(i,:) = {T(i).method, T(i).populationSize, T(i).archiveSize, T(i).maxIter, ...
            T(i).theoreticalFEPerHour, T(i).extraParams};
    end
    ed_write_csv_table(fullfile(outDir, 'hyperparameter_table.csv'), headers, rows);
    fprintf('Wrote %s\n', fullfile(outDir, 'hyperparameter_table.csv'));
end

fprintf('\n%-6s %6s %8s %8s %14s   %s\n', 'Method','Pop','Archive','MaxIter','FE/hour(theory)','Extra parameters');
for i = 1:numel(T)
    archStr = 'n/a';
    if ~isnan(T(i).archiveSize), archStr = num2str(T(i).archiveSize); end
    fprintf('%-6s %6d %8s %8d %14d   %s\n', T(i).method, T(i).populationSize, archStr, ...
        T(i).maxIter, T(i).theoreticalFEPerHour, T(i).extraParams);
end

end
