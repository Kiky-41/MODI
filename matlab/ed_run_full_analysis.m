function [results, ResA, ResB] = ed_run_full_analysis(systemLabel, config, outDir)
%ED_RUN_FULL_ANALYSIS Run the complete experiment -> statistics -> export
%pipeline (the same one main_experiment.m runs for the 42-unit system) on
%an arbitrary benchmark system, keyed by config.systemFn. Factored out so
%additional benchmark systems (added in response to a reviewer request
%for more than one test system -- see ed_system_data_10unit.m /
%ed_system_data_110unit.m, transcribed from Orero & Irving 1997) get the
%exact same statistical battery as the paper's own 42-unit case without
%duplicating ~150 lines of driver logic per system.
%
%   [results, ResA, ResB] = ED_RUN_FULL_ANALYSIS(systemLabel, config, outDir)
%
%   systemLabel : short string used as the export filename prefix, e.g.
%                 'ORERO10' or 'ORERO110' (files land in outDir as
%                 <systemLabel>_A_PerHour_*.csv / <systemLabel>_B_MultiRun_*.csv).
%   config      : passed straight through to ed_run_experiment (methods,
%                 N_TRIALS, trialsOverride, loadPerturbFrac, methodOpts,
%                 systemFn -- see ed_run_experiment.m for all fields),
%                 plus these additional fields read here:
%                   ALPHA           significance level (default 0.05)
%                   tostCostPairs   cell array of {methodA,methodB,label}
%                                   triples for ed_stat_key_contrasts_tost
%                                   on Design B daily cost (default {} --
%                                   skipped if empty)
%                   tostRuntimePairs  same, for results.runtimeSec
%                   sesoiFrac       TOST smallest-effect-size-of-interest
%                                   fraction (default 0.005, i.e. 0.5%%)
%   outDir      : directory to write CSV/xlsx exports and experiment_results.mat to
%
%   Returns results (ed_run_experiment's raw output), ResA (Design A
%   ed_analyze_design result), ResB (Design B ed_analyze_design result).

if ~exist(outDir, 'dir'), mkdir(outDir); end

ALPHA = ed_getopt(config, 'ALPHA', 0.05);
tostCostPairs = ed_getopt(config, 'tostCostPairs', {});
tostRuntimePairs = ed_getopt(config, 'tostRuntimePairs', {});
sesoiFrac = ed_getopt(config, 'sesoiFrac', 0.005);
methods = ed_getopt(config, 'methods', {'VAM-MODI','NWC-MODI','PSO','ABC','GWO','ACO','BA'});

fprintf('\n########## %s: master hyperparameter table ##########\n', systemLabel);
ed_hyperparameter_table(outDir);

fprintf('\n########## %s: running experiment ##########\n', systemLabel);
results = ed_run_experiment(config);
save(fullfile(outDir, 'experiment_results.mat'), 'results', '-v7');
fprintf('%s: experiment complete. Raw results saved to %s\n', systemLabel, fullfile(outDir, 'experiment_results.mat'));

fprintf('\n########## %s: statistical analysis (Design A, per-hour) ##########\n', systemLabel);
ResA = ed_analyze_design(results.CostHourlyMeanOverTrials, methods, ALPHA);
ed_export_analysis(outDir, [systemLabel '_A_PerHour'], methods, ResA.Descriptive, ...
    ResA.ShapiroWilk, ResA.ANOVA, ResA.TukeyHSD, ResA.Friedman, ...
    ResA.KendallsW, ResA.Nemenyi, ResA.Pairwise, ResA.Summary);

fprintf('\n########## %s: statistical analysis (Design B, multi-run) ##########\n', systemLabel);
[dataB, commonTrials] = ed_align_trials(results.CostDaily, results.trialIndex, methods);
fprintf('%s: Design B common trials across all methods: n=%d\n', systemLabel, numel(commonTrials));
ResB = ed_analyze_design(dataB, methods, ALPHA);
ed_export_analysis(outDir, [systemLabel '_B_MultiRun'], methods, ResB.Descriptive, ...
    ResB.ShapiroWilk, ResB.ANOVA, ResB.TukeyHSD, ResB.Friedman, ...
    ResB.KendallsW, ResB.Nemenyi, ResB.Pairwise, ResB.Summary);

fprintf('\n########## %s: mean daily cost by method (Design A, hourly mean x horizon) ##########\n', systemLabel);
for i = 1:numel(methods)
    f = ed_field_name(methods{i});
    fprintf('  %-18s : %.4f\n', methods{i}, sum(results.CostHourlyMeanOverTrials.(f)));
end

fprintf('\n########## %s: evaluation-budget fairness (mean per trial) ##########\n', systemLabel);
fprintf('%-12s %18s %22s\n', 'Method', 'MeanTotalWorkUnits', 'WorkUnitType');
for i = 1:numel(methods)
    f = ed_field_name(methods{i});
    if isfield(results, 'meanFuncEvals') && isfield(results.meanFuncEvals, f)
        if any(strcmp(methods{i}, {'VAM-MODI','NWC-MODI'}))
            unitType = 'MODI pivots';
        else
            unitType = 'fitness evals';
        end
        fprintf('%-12s %18.1f %22s\n', methods{i}, results.meanFuncEvals.(f), unitType);
    end
end

fprintf('\n########## %s: ramp-constraint binding activity ##########\n', systemLabel);
fprintf('(Method-independent for a given load scenario -- shown once, from the first method''s trials.\n');
fprintf(' Note: for the Orero & Irving unit-commitment systems, RampUp=RampDown=Pmax by construction\n');
fprintf(' (no ramp data published -- see ed_system_data_10unit.m/ed_system_data_110unit.m headers), so\n');
fprintf(' both counts are expected to be ~0 here; this line is informative, not a bug, for those systems.)\n');
fRamp = ed_field_name(methods{1});
if isfield(results, 'meanRampBindingLower') && isfield(results.meanRampBindingLower, fRamp)
    fprintf('  Mean units with ramp-DOWN binding per trial : %.2f\n', results.meanRampBindingLower.(fRamp));
    fprintf('  Mean units with ramp-UP binding per trial   : %.2f\n', results.meanRampBindingUpper.(fRamp));
end

if ~isempty(tostCostPairs)
    fprintf('\n########## %s: key-contrast equivalence testing (TOST, Design B cost) ##########\n', systemLabel);
    try
        ed_stat_key_contrasts_tost(dataB, tostCostPairs, ALPHA, sesoiFrac, outDir, [systemLabel '_key_contrasts_tost_cost']);
    catch ME
        fprintf('%s: Design B cost TOST FAILED: %s\n', systemLabel, ME.message);
    end
end

if ~isempty(tostRuntimePairs)
    fprintf('\n########## %s: key-contrast equivalence testing (TOST, runtime) ##########\n', systemLabel);
    try
        ed_stat_key_contrasts_tost(results.runtimeSec, tostRuntimePairs, ALPHA, sesoiFrac, outDir, [systemLabel '_key_contrasts_tost_runtime']);
    catch ME
        fprintf('%s: runtime TOST FAILED: %s\n', systemLabel, ME.message);
    end
end

fprintf('\n%s: all CSV/xlsx result tables written under: %s\n', systemLabel, outDir);

end
