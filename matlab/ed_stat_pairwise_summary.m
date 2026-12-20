function S = ed_stat_pairwise_summary(pairwiseDetail)
%ED_STAT_PAIRWISE_SUMMARY Aggregate ed_stat_pairwise_detail's per-pair
%results into the single-column summary table format requested:
%   Total Pairwise Comparisons
%   Significant (Paired t-test)
%   Significant (Wilcoxon Signed-Rank Test)
%   Significant (Holm Correction)
%   Significant (False Discovery Rate)
%   Average Cohen's dz
%   Maximum Cohen's dz
%   Minimum Cohen's dz
%(max/min/average Cohen's dz are reported by MAGNITUDE |dz|, since dz's
%sign only reflects the arbitrary methodA-vs-methodB ordering of a pair,
%not the strength of the effect.)

nPairs = numel(pairwiseDetail);
absDz = abs([pairwiseDetail.cohensDz]);

S.TotalPairwiseComparisons = nPairs;
S.Significant_PairedTTest = sum([pairwiseDetail.sig_t]);
S.Significant_WilcoxonSignedRank = sum([pairwiseDetail.sig_wilcoxon]);
S.Significant_HolmCorrection = sum([pairwiseDetail.sig_holm]);
S.Significant_FalseDiscoveryRate = sum([pairwiseDetail.sig_fdr]);
S.AverageCohensDz = mean(absDz);
S.MaximumCohensDz = max(absDz);
S.MinimumCohensDz = min(absDz);

end
