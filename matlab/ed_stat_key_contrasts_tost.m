function KC = ed_stat_key_contrasts_tost(dataStruct, methodPairs, alpha, sesoiFrac, outDir, fileTag)
%ED_STAT_KEY_CONTRASTS_TOST Run a TOST equivalence test (ed_stat_tost.m)
%on a short, explicitly-named list of method pairs, added in response to
%two related reviewer points: (1) a non-significant paired t-test/Wilcoxon
%result (e.g. VAM-MODI vs NWC-MODI) is only an absence of evidence for a
%difference, not positive evidence of practical equivalence, and (2) any
%claim of "no economically meaningful difference" needs an explicit
%economic-significance threshold rather than relying on statistical
%significance alone. This function is DELIBERATELY separate from the
%blanket per-pair ed_stat_pairwise_detail.m battery (which now reports a
%95% CI for every pair unconditionally, needing no threshold) because
%choosing a smallest-effect-size-of-interest (sesoi) is a domain judgement
%that should only be made for the specific pairs a paper actually claims
%are "practically the same," not silently applied to all C(k,2) pairs.
%
%   KC = ED_STAT_KEY_CONTRASTS_TOST(dataStruct, methodPairs, alpha, sesoiFrac, outDir)
%
%   dataStruct   : struct keyed by ed_field_name(method) -> equal-length
%                  paired sample vector (e.g. results.CostDaily for Design
%                  B daily-total cost, or results.runtimeSec for runtime).
%   methodPairs  : cell array of 1x2 or 1x3 cellstrs, {methodA, methodB}
%                  or {methodA, methodB, label}; label defaults to
%                  "methodA vs methodB" if omitted. Example:
%                      { {'VAM-MODI','NWC-MODI'}, ...
%                        {'ACO','VAM-MODI'}, ...
%                        {'ABC','ACO'} }
%   alpha        : per-side TOST significance level (default 0.05)
%   sesoiFrac    : smallest-effect-size-of-interest, expressed as a
%                  FRACTION of the pooled mean of the two samples being
%                  compared (default 0.005, i.e. 0.5%) -- an explicit,
%                  documented "economic/practical significance threshold"
%                  rather than an arbitrary absolute number, since the
%                  same absolute IDR or second value means something very
%                  different for VAM-MODI/NWC-MODI (tens of billions of
%                  IDR / tens of seconds) than for the metaheuristics
%                  (same order of magnitude cost, sub-second runtime).
%                  Override per call if the paper's own economic-
%                  significance discussion settles on a different bound.
%   outDir       : if supplied, also writes <fileTag>.csv there.
%   fileTag      : base filename (no extension) for the CSV export when
%                  outDir is supplied (default 'key_contrasts_tost'); pass
%                  a distinct tag per call (e.g. 'key_contrasts_tost_cost',
%                  'key_contrasts_tost_runtime') so multiple calls writing
%                  to the same outDir don't overwrite each other.
%
%   KC is a struct array with fields: methodA, methodB, label, n,
%   meanDiff, sesoi, pTOST, p1, p2, ci90Low, ci90High, equivalent
%   (logical, true iff pTOST < alpha, i.e. both one-sided nulls rejected).

if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 4 || isempty(sesoiFrac), sesoiFrac = 0.005; end
if nargin < 6 || isempty(fileTag), fileTag = 'key_contrasts_tost'; end

KC = struct('methodA', {}, 'methodB', {}, 'label', {}, 'n', {}, ...
    'meanDiff', {}, 'sesoi', {}, 'pTOST', {}, 'p1', {}, 'p2', {}, ...
    'ci90Low', {}, 'ci90High', {}, 'equivalent', {});

for k = 1:numel(methodPairs)
    pairSpec = methodPairs{k};
    methodA = pairSpec{1};
    methodB = pairSpec{2};
    if numel(pairSpec) >= 3
        label = pairSpec{3};
    else
        label = sprintf('%s vs %s', methodA, methodB);
    end

    x = dataStruct.(ed_field_name(methodA));
    y = dataStruct.(ed_field_name(methodB));
    x = x(:); y = y(:);

    if numel(x) ~= numel(y)
        error('ed_stat_key_contrasts_tost:lengthMismatch', ...
            '"%s" and "%s" have different sample sizes (%d vs %d).', ...
            methodA, methodB, numel(x), numel(y));
    end

    pooledMean = mean([x; y]);
    sesoi = sesoiFrac * abs(pooledMean);
    if sesoi <= 0
        warning('ed_stat_key_contrasts_tost:zeroSesoi', ...
            'Pooled mean for "%s" is zero/near-zero; sesoi collapsed to 0, TOST will be uninformative.', label);
    end

    [pTOST, p1, p2, ciLow, ciHigh, equivalent, meanDiff] = ed_stat_tost(x, y, sesoi, alpha);

    row.methodA = methodA;
    row.methodB = methodB;
    row.label = label;
    row.n = numel(x);
    row.meanDiff = meanDiff;
    row.sesoi = sesoi;
    row.pTOST = pTOST;
    row.p1 = p1;
    row.p2 = p2;
    row.ci90Low = ciLow;
    row.ci90High = ciHigh;
    row.equivalent = equivalent;

    KC(end+1) = row; %#ok<AGROW>

    fprintf('[TOST] %-28s n=%-3d meanDiff=%.6g  sesoi=+/-%.6g  pTOST=%.4g  -> %s\n', ...
        label, row.n, meanDiff, sesoi, pTOST, ed_local_yesno(equivalent));
end

if nargin >= 5 && ~isempty(outDir)
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    [h, r] = ed_structarray_to_rows(KC);
    csvPath = fullfile(outDir, [fileTag '.csv']);
    ed_write_csv_table(csvPath, h, r);
    fprintf('Wrote %s\n', csvPath);
end

end

function s = ed_local_yesno(tf)
if tf
    s = 'EQUIVALENT (both one-sided nulls rejected)';
else
    s = 'not equivalent at this alpha/sesoi';
end
end
