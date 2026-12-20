function [pTOST, p1, p2, ciLow, ciHigh, equivalent, meanDiff] = ed_stat_tost(x, y, sesoi, alpha)
%ED_STAT_TOST Two One-Sided Tests (TOST) equivalence test on paired
%differences d_i = x_i - y_i, against a symmetric smallest-effect-size-of-
%interest bound +/- sesoi. Added in response to a reviewer request:
%a NON-significant paired t-test / Wilcoxon result (e.g. VAM-MODI vs
%NWC-MODI) only shows "failure to reject a difference," which is not the
%same as positive evidence of practical equivalence. TOST supplies that
%positive evidence when both one-sided null hypotheses (difference <=
%-sesoi, difference >= +sesoi) are rejected.
%
%   [pTOST, p1, p2, ciLow, ciHigh, equivalent, meanDiff] = ...
%       ED_STAT_TOST(x, y, sesoi, alpha)
%
%   x, y   : equal-length paired samples
%   sesoi  : smallest effect size of interest, in the SAME units as x-y
%            (e.g. an economically-negligible daily-cost difference in
%            IDR, or a negligible number of MW/hour); must be supplied by
%            the caller -- there is no universal default, since "practically
%            equivalent" is a domain judgement, not a statistical one.
%   alpha  : per-side significance level (default 0.05, i.e. a 90% CI is
%            the two-sided interval consistent with TOST at this alpha)
%
%   Test 1 (lower bound):  H0: meanDiff <= -sesoi   vs  Ha: meanDiff > -sesoi
%       t1 = (meanDiff + sesoi) / se ;  p1 = 1 - tcdf(t1, df)
%   Test 2 (upper bound):  H0: meanDiff >=  sesoi   vs  Ha: meanDiff < sesoi
%       t2 = (meanDiff - sesoi) / se ;  p2 = tcdf(t2, df)
%   pTOST = max(p1, p2); the two one-sided nulls are BOTH rejected (hence
%   equivalence is declared) iff pTOST < alpha, equivalently iff the
%   (1-2*alpha)*100% two-sided CI on meanDiff (ciLow, ciHigh, returned
%   here at level 1-2*alpha) falls entirely within [-sesoi, +sesoi].

if nargin < 4 || isempty(alpha)
    alpha = 0.05;
end
if nargin < 3 || isempty(sesoi)
    error('ed_stat_tost:missingSesoi', ...
        'sesoi (smallest effect size of interest) must be supplied explicitly.');
end

d = x(:) - y(:);
n = numel(d);
df = n - 1;
meanDiff = mean(d);
sdv = std(d);
se = sdv / sqrt(n);

if se == 0
    if abs(meanDiff) < sesoi
        p1 = 0; p2 = 0;
    else
        p1 = 1; p2 = 1;
    end
    pTOST = max(p1, p2);
    ciLow = meanDiff; ciHigh = meanDiff;
    equivalent = pTOST < alpha;
    return;
end

t1 = (meanDiff + sesoi) / se;
p1 = 1 - ed_dist_tcdf(t1, df);

t2 = (meanDiff - sesoi) / se;
p2 = ed_dist_tcdf(t2, df);

pTOST = max(p1, p2);
equivalent = pTOST < alpha;

% (1-2*alpha)*100% two-sided CI -- the standard companion interval for a
% TOST run at this alpha (e.g. alpha=0.05 -> a 90% CI); equivalence at
% level alpha is exactly the statement that this interval lies inside
% [-sesoi, +sesoi].
tCrit = ed_dist_tinv(1 - alpha, df);
ciLow = meanDiff - tCrit * se;
ciHigh = meanDiff + tCrit * se;

end
