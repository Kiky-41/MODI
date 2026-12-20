function Nm = ed_stat_nemenyi(friedmanResult, alpha)
%ED_STAT_NEMENYI Nemenyi post-hoc test following a significant Friedman
%test: pairwise comparison of MEAN RANKS using the studentized range
%distribution with df=Inf (large-sample / known-rank-variance
%approximation -- the standard Nemenyi/Demsar-2006 formulation).
%Implemented from first principles (ed_dist_studentized_range_cdf/_crit),
%no Statistics Toolbox dependency.
%
%   Critical difference: CD = q_{alpha,k,Inf} * sqrt(k*(k+1)/(12*N))
%   (equivalent to Demsar's CD = q_alpha*sqrt(k*(k+1)/(6*N)) with his
%   q_alpha = q_{alpha,k,Inf}/sqrt(2); verified to give identical CD.)
%   Two methods are declared significantly different if their mean-rank
%   difference exceeds CD.

if nargin < 2, alpha = 0.05; end

k = friedmanResult.k;
n = friedmanResult.n;
meanRanks = friedmanResult.meanRanks;

qCrit = ed_dist_studentized_range_crit(k, Inf, alpha);
seRank = sqrt(k * (k + 1) / (12 * n));
CD = qCrit * seRank;

pairs = nchoosek(1:k, 2);
nPairs = size(pairs, 1);

Nm = struct('methodA', {}, 'methodB', {}, 'meanRankDiff', {}, 'q', {}, ...
    'pValue', {}, 'CD', {}, 'significant', {});

for p = 1:nPairs
    i = pairs(p,1); j = pairs(p,2);
    diff = meanRanks(i) - meanRanks(j);
    q = abs(diff) / seRank;
    pv = 1 - ed_dist_studentized_range_cdf(q, k, Inf);
    pv = min(1, max(0, pv));

    row.methodA = friedmanResult.methodNames{i};
    row.methodB = friedmanResult.methodNames{j};
    row.meanRankDiff = diff;
    row.q = q;
    row.pValue = pv;
    row.CD = CD;
    row.significant = abs(diff) > CD;

    Nm(end+1) = row; %#ok<AGROW>
end

end
