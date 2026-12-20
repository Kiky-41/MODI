function Pw = ed_stat_pairwise_detail(dataStruct, methodOrder, alpha)
%ED_STAT_PAIRWISE_DETAIL For every pair of methods in methodOrder, run a
%paired t-test AND a Wilcoxon signed-rank test on their (equal-length,
%aligned) paired samples, report Cohen's dz, a 95% confidence interval on
%the paired mean difference, and Holm/FDR-adjust the paired-t p-values
%across all pairs (the parametric test is treated as the primary
%inferential result; Wilcoxon's raw and Holm/FDR-adjusted p-values are
%reported alongside it as the robustness check).
%
%   The paired-mean-difference confidence interval (meanDiff, ciLow,
%   ciHigh, via ed_stat_paired_ci -- added in response to a reviewer
%   request) is reported for EVERY pair unconditionally, since it needs no
%   domain-specific threshold: it communicates the size and uncertainty of
%   a difference regardless of significance. It is NOT the same as
%   equivalence testing (a narrow, significant CI still shows a real
%   difference; only a CI entirely inside a pre-specified
%   smallest-effect-size-of-interest supports "practically equivalent") --
%   for that, see ed_stat_tost.m and ed_stat_key_contrasts_tost.m, which
%   are run separately (as a distinct, deliberately opt-in analysis) on a
%   short list of specific pairs the paper actually discusses as
%   "statistically indistinguishable," since choosing a sesoi threshold is
%   a domain judgement that should not be silently defaulted for all
%   C(k,2) pairs here.
if nargin < 3, alpha = 0.05; end

k = numel(methodOrder);
pairs = nchoosek(1:k, 2);
nPairs = size(pairs, 1);

% NOTE: only declare the fields assigned inside the per-pair loop below --
% the Holm/FDR-adjusted fields are added to each existing element in a
% second pass once all raw p-values are known (struct-array index
% assignment requires the assigned struct to have exactly the same field
% set as the array's current fields, so mixing that into one loop would
% require every field up front, before the corrections can be computed).
Pw = struct('methodA', {}, 'methodB', {}, 'n', {}, ...
    't', {}, 'tDf', {}, 'tP', {}, ...
    'wilcoxonW', {}, 'wilcoxonP', {}, 'cohensDz', {}, ...
    'meanDiff', {}, 'ci95Low', {}, 'ci95High', {});

tPvals = zeros(nPairs, 1);
wPvals = zeros(nPairs, 1);

for p = 1:nPairs
    i = pairs(p,1); j = pairs(p,2);
    x = dataStruct.(ed_field_name(methodOrder{i}));
    y = dataStruct.(ed_field_name(methodOrder{j}));
    x = x(:); y = y(:);

    if numel(x) ~= numel(y)
        error('ed_stat_pairwise_detail:lengthMismatch', ...
            'Method "%s" and "%s" have different sample sizes (%d vs %d).', ...
            methodOrder{i}, methodOrder{j}, numel(x), numel(y));
    end

    [tStat, tDf, tP] = ed_stat_ttest_paired(x, y);
    [Wstat, wP] = ed_stat_wilcoxon_signed_rank(x, y);
    dz = ed_stat_cohens_dz(x, y);
    [meanDiff, ciLow, ciHigh] = ed_stat_paired_ci(x, y, 1 - alpha);

    row.methodA = methodOrder{i};
    row.methodB = methodOrder{j};
    row.n = numel(x);
    row.t = tStat;
    row.tDf = tDf;
    row.tP = tP;
    row.wilcoxonW = Wstat;
    row.wilcoxonP = wP;
    row.cohensDz = dz;
    row.meanDiff = meanDiff;
    row.ci95Low = ciLow;
    row.ci95High = ciHigh;

    Pw(end+1) = row; %#ok<AGROW>
    tPvals(p) = tP;
    wPvals(p) = wP;
end

[tP_holm, sig_holm] = ed_stat_holm_correction(tPvals, alpha);
[tP_fdr, sig_fdr] = ed_stat_fdr_correction(tPvals, alpha);
[wP_holm, ~] = ed_stat_holm_correction(wPvals, alpha);
[wP_fdr, ~] = ed_stat_fdr_correction(wPvals, alpha);

for p = 1:nPairs
    Pw(p).tP_holm = tP_holm(p);
    Pw(p).tP_fdr = tP_fdr(p);
    Pw(p).wilcoxonP_holm = wP_holm(p);
    Pw(p).wilcoxonP_fdr = wP_fdr(p);
    Pw(p).sig_t = Pw(p).tP <= alpha;
    Pw(p).sig_wilcoxon = Pw(p).wilcoxonP <= alpha;
    Pw(p).sig_holm = sig_holm(p);
    Pw(p).sig_fdr = sig_fdr(p);
end

end
