function [pAdj, reject] = ed_stat_holm_correction(pValues, alpha)
%ED_STAT_HOLM_CORRECTION Holm (1979) step-down Bonferroni correction for
%multiple comparisons. pValues is a vector of raw p-values (any order);
%pAdj is returned in the SAME order as the input. reject(i)=true if
%pAdj(i)<=alpha.
if nargin < 2, alpha = 0.05; end

p = pValues(:);
m = numel(p);
[sortedP, ord] = sort(p, 'ascend');

adjSorted = zeros(m, 1);
runningMax = 0;
for i = 1:m
    val = (m - i + 1) * sortedP(i);
    runningMax = max(runningMax, val);
    adjSorted(i) = min(1, runningMax);
end

pAdj = zeros(m, 1);
pAdj(ord) = adjSorted;
reject = pAdj <= alpha;

pAdj = reshape(pAdj, size(pValues));
reject = reshape(reject, size(pValues));

end
