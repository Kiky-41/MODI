function [pAdj, reject] = ed_stat_fdr_correction(pValues, alpha)
%ED_STAT_FDR_CORRECTION Benjamini-Hochberg (1995) false discovery rate
%correction for multiple comparisons. pValues is a vector of raw p-values
%(any order); pAdj is returned in the SAME order as the input.
%reject(i)=true if pAdj(i)<=alpha.
if nargin < 2, alpha = 0.05; end

p = pValues(:);
m = numel(p);
[sortedP, ord] = sort(p, 'ascend');

adjSorted = zeros(m, 1);
runningMin = 1;
for i = m:-1:1
    val = sortedP(i) * m / i;
    runningMin = min(runningMin, val);
    adjSorted(i) = min(1, runningMin);
end

pAdj = zeros(m, 1);
pAdj(ord) = adjSorted;
reject = pAdj <= alpha;

pAdj = reshape(pAdj, size(pValues));
reject = reshape(reject, size(pValues));

end
