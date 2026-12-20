function [meanDiff, ciLow, ciHigh, se, df, tCrit] = ed_stat_paired_ci(x, y, confLevel)
%ED_STAT_PAIRED_CI Two-sided (1-alpha) confidence interval for the mean of
%paired differences d_i = x_i - y_i, using the standard paired-t formula
%mean(d) +/- t_crit(df,alpha/2) * se(d), se(d) = std(d)/sqrt(n). Added in
%response to a reviewer request for explicit CIs on key paired contrasts
%(e.g. VAM-MODI vs NWC-MODI cost, ACO vs VAM-MODI cost, ABC vs ACO cost,
%runtime VAM-MODI vs NWC-MODI) rather than only a p-value, since a p-value
%alone does not communicate the size or practical uncertainty of a
%difference.
%
%   [meanDiff, ciLow, ciHigh, se, df, tCrit] = ED_STAT_PAIRED_CI(x, y, confLevel)
%
%   x, y       : equal-length paired samples (vectors)
%   confLevel  : confidence level, e.g. 0.95 (default 0.95)
%
%   Returns the same tStat/df/pValue convention as ED_STAT_TTEST_PAIRED
%   would report for the SAME data (calling both on (x,y) is consistent:
%   df here equals ED_STAT_TTEST_PAIRED's df, and meanDiff/se together
%   reproduce its tStat = meanDiff/se), but this function reports the
%   interval estimate rather than only the hypothesis-test p-value.

if nargin < 3 || isempty(confLevel)
    confLevel = 0.95;
end

d = x(:) - y(:);
n = numel(d);
df = n - 1;
meanDiff = mean(d);
sdv = std(d);
se = sdv / sqrt(n);

alpha = 1 - confLevel;
if se == 0
    tCrit = 0;
    ciLow = meanDiff;
    ciHigh = meanDiff;
    return;
end

tCrit = ed_dist_tinv(1 - alpha/2, df);
ciLow = meanDiff - tCrit * se;
ciHigh = meanDiff + tCrit * se;

end
