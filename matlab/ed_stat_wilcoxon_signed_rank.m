function [Wstat, pValue] = ed_stat_wilcoxon_signed_rank(x, y)
%ED_STAT_WILCOXON_SIGNED_RANK Two-sided Wilcoxon signed-rank test on
%paired samples (x_i, y_i), normal approximation with tie correction and
%continuity correction (matches R's wilcox.test(..., correct=TRUE) /
%SciPy's wilcoxon(..., mode='approx', zero_method='wilcox') convention),
%implemented from scratch (no Statistics Toolbox signrank() dependency).
%Zero differences are dropped before ranking ("Wilcoxon" zero-handling).

d = x(:) - y(:);
d = d(d ~= 0);
n = numel(d);

if n == 0
    Wstat = 0;
    pValue = 1;
    return;
end

absd = abs(d);
sgn = sign(d);

[sortedAbs, ord] = sort(absd);
ranks = zeros(n, 1);

k = 1;
while k <= n
    kk = k;
    while kk < n && sortedAbs(kk+1) == sortedAbs(k)
        kk = kk + 1;
    end
    avgRank = (k + kk) / 2;
    % ord(k:kk) gives the ORIGINAL indices of the tied elements, so this
    % assignment already places each rank at its original position --
    % 'ranks' is indexed in original order, not sorted order.
    ranks(ord(k:kk)) = avgRank;
    k = kk + 1;
end

Wplus = sum(ranks(sgn > 0));
Wminus = sum(ranks(sgn < 0));

Wstat = min(Wplus, Wminus);

meanW = n * (n + 1) / 4;

% Tie correction term: sum(t^3 - t) over groups of tied |d| values
[uniqAbs, ~, grpIdx] = unique(sortedAbs);
tieCounts = accumarray(grpIdx, 1);
tieCorrection = sum(tieCounts.^3 - tieCounts) / 48;

varW = n * (n + 1) * (2*n + 1) / 24 - tieCorrection;

if varW <= 0
    pValue = 1;
    return;
end

diffFromMean = Wplus - meanW;
cc = 0.5 * sign(diffFromMean);
if diffFromMean == 0
    z = 0;
else
    z = (diffFromMean - cc) / sqrt(varW);
end

pValue = 2 * (1 - ed_dist_normcdf(abs(z)));
pValue = min(1, max(0, pValue));

end
