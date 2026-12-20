function Tk = ed_stat_tukey_hsd(dataStruct, methodOrder, anovaResult, alpha)
%ED_STAT_TUKEY_HSD Tukey's Honestly Significant Difference post-hoc test
%following a one-way ANOVA (ed_stat_anova1), for every pair of methods.
%Uses the Tukey-Kramer generalization for possibly-unequal group sizes.
%Implemented from the standard formulas + ed_dist_studentized_range_cdf /
%_crit (no Statistics Toolbox multcompare() dependency).
if nargin < 4, alpha = 0.05; end

k = numel(methodOrder);
MSW = anovaResult.MSW;
dfW = anovaResult.dfW;
means = anovaResult.groupMeans;
ns = anovaResult.groupN;

qCrit = ed_dist_studentized_range_crit(k, dfW, alpha);

pairs = nchoosek(1:k, 2);
nPairs = size(pairs, 1);

Tk = struct('methodA', {}, 'methodB', {}, 'meanDiff', {}, 'seDiff', {}, ...
    'q', {}, 'pValue', {}, 'qCrit', {}, 'ciLower', {}, 'ciUpper', {}, 'significant', {});

for p = 1:nPairs
    i = pairs(p,1); j = pairs(p,2);
    diff = means(i) - means(j);
    se = sqrt(MSW/2 * (1/ns(i) + 1/ns(j)));
    if se > 0
        q = abs(diff) / se;
    else
        q = Inf;
    end
    pv = 1 - ed_dist_studentized_range_cdf(q, k, dfW);
    pv = min(1, max(0, pv));

    row.methodA = methodOrder{i};
    row.methodB = methodOrder{j};
    row.meanDiff = diff;
    row.seDiff = se;
    row.q = q;
    row.pValue = pv;
    row.qCrit = qCrit;
    row.ciLower = diff - qCrit * se;
    row.ciUpper = diff + qCrit * se;
    row.significant = pv <= alpha;

    Tk(end+1) = row; %#ok<AGROW>
end

end
