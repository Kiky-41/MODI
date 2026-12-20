function [aligned, commonTrials] = ed_align_trials(costDaily, trialIndex, methodOrder)
%ED_ALIGN_TRIALS Build an aligned (equal-length, paired-by-trial) struct
%for the multi-run design (B) from ed_run_experiment's results.CostDaily /
%results.trialIndex, which can have different lengths/trial numbers per
%method (different trialsOverride counts, or individual trial failures).
%Only trial indices present for EVERY method in methodOrder are kept, in
%increasing order, so paired t-test / Wilcoxon / Friedman / Nemenyi see a
%genuinely matched sample (same perturbed load scenario for every method
%at each retained index).

commonTrials = trialIndex.(ed_field_name(methodOrder{1}));
for i = 2:numel(methodOrder)
    commonTrials = intersect(commonTrials, trialIndex.(ed_field_name(methodOrder{i})));
end
commonTrials = sort(commonTrials);

if isempty(commonTrials)
    error('ed_align_trials:noCommonTrials', ...
        'No trial index is common to every requested method -- cannot build a paired multi-run sample.');
end

aligned = struct();
for i = 1:numel(methodOrder)
    f = ed_field_name(methodOrder{i});
    [~, pos] = ismember(commonTrials, trialIndex.(f));
    aligned.(f) = costDaily.(f)(pos);
end

end
