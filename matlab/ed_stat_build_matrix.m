function M = ed_stat_build_matrix(dataStruct, methodOrder)
%ED_STAT_BUILD_MATRIX Stack the (equal-length, ALIGNED/paired) vectors for
%each method in methodOrder into an (n x k) matrix -- column j = method
%methodOrder{j}. Errors if the methods do not all have the same n, since
%every paired test (paired t, Wilcoxon, Friedman, Nemenyi) requires that;
%for the multi-run design where trial counts can differ across methods
%(ed_run_experiment's trialsOverride / per-method trial failures), align
%by common trial index (see ed_run_experiment's results.trialIndex)
%BEFORE calling this.
k = numel(methodOrder);
n = numel(dataStruct.(ed_field_name(methodOrder{1})));

M = zeros(n, k);
for j = 1:k
    x = dataStruct.(ed_field_name(methodOrder{j}));
    x = x(:);
    if numel(x) ~= n
        error('ed_stat_build_matrix:lengthMismatch', ...
            ['Method "%s" has %d samples but method "%s" has %d. All methods ' ...
             'must have the SAME, ALIGNED number of paired samples -- for the ' ...
             'multi-run design, intersect by trial index first.'], ...
            methodOrder{j}, numel(x), methodOrder{1}, n);
    end
    M(:, j) = x;
end
end
