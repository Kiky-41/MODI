function [tStat, df, pValue] = ed_stat_ttest_paired(x, y)
%ED_STAT_TTEST_PAIRED Two-sided paired-samples t-test on (x_i - y_i),
%implemented from the standard formula + ed_dist_tcdf (no Statistics
%Toolbox ttest() dependency).
d = x(:) - y(:);
n = numel(d);
df = n - 1;
sdv = std(d);
if sdv == 0
    if mean(d) == 0
        tStat = 0;
        pValue = 1;
    else
        tStat = sign(mean(d)) * Inf;
        pValue = 0;
    end
    return;
end
tStat = mean(d) / (sdv / sqrt(n));
pValue = 2 * (1 - ed_dist_tcdf(abs(tStat), df));
pValue = min(1, max(0, pValue));
end
