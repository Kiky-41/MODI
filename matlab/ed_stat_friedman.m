function Fr = ed_stat_friedman(dataMatrix, methodNames)
%ED_STAT_FRIEDMAN Friedman test for a randomized complete block design:
%dataMatrix is (n blocks x k treatments) -- here, n = hours (or trials)
%as the block/pairing factor and k = methods as the treatment factor,
%exactly the repeated-measures structure of this experiment. Implemented
%from the standard rank-sum formula (with the standard tie correction) +
%ed_dist_chi2cdf (no Statistics Toolbox friedman() dependency).
%
%   methodNames (optional cellstr, length k) is stored on the output so
%   ed_stat_nemenyi can label its pairwise comparisons.
%
%   Fr.chi2, Fr.df, Fr.pValue, Fr.rankSums, Fr.meanRanks

[n, k] = size(dataMatrix);

if nargin < 2 || isempty(methodNames)
    methodNames = arrayfun(@(x) sprintf('Method%d', x), 1:k, 'UniformOutput', false);
end

R = zeros(n, k);
tieCorrectionSum = 0;

for b = 1:n
    row = dataMatrix(b, :);
    [sortedVals, ord] = sort(row);
    ranks = zeros(1, k);
    c = 1;
    while c <= k
        cc = c;
        while cc < k && sortedVals(cc+1) == sortedVals(c)
            cc = cc + 1;
        end
        avgRank = (c + cc) / 2;
        ranks(ord(c:cc)) = avgRank;
        t = cc - c + 1;
        if t > 1
            tieCorrectionSum = tieCorrectionSum + (t^3 - t);
        end
        c = cc + 1;
    end
    R(b, :) = ranks;
end

rankSums = sum(R, 1);

chi2_raw = (12 / (n * k * (k + 1))) * sum(rankSums.^2) - 3 * n * (k + 1);

C = 1 - tieCorrectionSum / (n * k * (k^2 - 1));
if C > 0
    chi2 = chi2_raw / C;
else
    chi2 = chi2_raw;
end

df = k - 1;
pValue = 1 - ed_dist_chi2cdf(chi2, df);
pValue = min(1, max(0, pValue));

Fr.n = n;
Fr.k = k;
Fr.chi2 = chi2;
Fr.chi2_uncorrected = chi2_raw;
Fr.df = df;
Fr.pValue = pValue;
Fr.rankSums = rankSums;
Fr.meanRanks = rankSums / n;
Fr.ranks = R;
Fr.methodNames = methodNames(:).';

end
