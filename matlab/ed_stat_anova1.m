function A = ed_stat_anova1(dataStruct, methodOrder)
%ED_STAT_ANOVA1 One-way ANOVA (independent-groups formulation, groups =
%methods) comparing all methods in methodOrder, implemented from the
%standard sums-of-squares formulas + ed_dist_fcdf (no Statistics Toolbox
%anova1() dependency). Also reports eta-squared and omega-squared effect
%sizes.
%
%   NOTE ON DESIGN: the samples being compared are repeated-measures
%   (paired by hour, or paired by trial/load-scenario -- see
%   ed_run_experiment.m), not independent groups. One-way ANOVA ignores
%   that pairing (it is requested explicitly alongside the Friedman test,
%   which DOES respect the pairing and is the more appropriate omnibus
%   test for this design); report both and prefer Friedman's conclusion
%   when they disagree.

k = numel(methodOrder);
groupMeans = zeros(k, 1);
groupN = zeros(k, 1);
grandSum = 0;
grandN = 0;
allX = [];
allG = [];

for i = 1:k
    x = dataStruct.(ed_field_name(methodOrder{i}));
    x = x(:);
    groupMeans(i) = mean(x);
    groupN(i) = numel(x);
    grandSum = grandSum + sum(x);
    grandN = grandN + numel(x);
    allX = [allX; x]; %#ok<AGROW>
    allG = [allG; i * ones(numel(x), 1)]; %#ok<AGROW>
end

grandMean = grandSum / grandN;

SSB = sum(groupN .* (groupMeans - grandMean).^2);
SSW = 0;
for i = 1:k
    x = dataStruct.(ed_field_name(methodOrder{i}));
    SSW = SSW + sum((x(:) - groupMeans(i)).^2);
end
SST = SSB + SSW;

dfB = k - 1;
dfW = grandN - k;

MSB = SSB / dfB;
MSW = SSW / dfW;

if MSW > 0
    F = MSB / MSW;
else
    F = Inf;
end
pValue = 1 - ed_dist_fcdf(F, dfB, dfW);
pValue = min(1, max(0, pValue));

etaSq = SSB / SST;
if (SST + MSW) > 0
    omegaSq = (SSB - dfB * MSW) / (SST + MSW);
else
    omegaSq = NaN;
end
omegaSq = max(0, omegaSq);

A.methods = methodOrder;
A.groupN = groupN;
A.groupMeans = groupMeans;
A.grandMean = grandMean;
A.SSB = SSB;
A.SSW = SSW;
A.SST = SST;
A.dfB = dfB;
A.dfW = dfW;
A.MSB = MSB;
A.MSW = MSW;
A.F = F;
A.pValue = pValue;
A.etaSquared = etaSq;
A.omegaSquared = omegaSq;

end
