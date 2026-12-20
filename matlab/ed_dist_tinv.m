function x = ed_dist_tinv(p, df)
%ED_DIST_TINV Inverse Student's t CDF (quantile function), via monotone
%bisection on ED_DIST_TCDF (base MATLAB/Octave, no Statistics Toolbox
%dependency, matching the rest of the ed_dist_* / ed_stat_* family which
%is deliberately toolbox-free). Accurate to ~1e-10 in x, which is far
%finer than needed for any confidence-interval or equivalence-test use in
%this package.
%
%   x = ED_DIST_TINV(p, df)   0<p<1, df>0 (scalar or same-size arrays)
%
%   Used by ED_STAT_PAIRED_CI (two-sided confidence intervals for paired
%   mean differences) and, indirectly, by ED_STAT_TOST (equivalence
%   testing), both added in response to reviewer requests for confidence
%   intervals on key paired contrasts and a formal equivalence test for
%   "practically identical" method pairs (e.g. VAM-MODI vs NWC-MODI).

if isscalar(df) && ~isscalar(p)
    df = repmat(df, size(p));
end
if isscalar(p) && ~isscalar(df)
    p = repmat(p, size(df));
end

x = zeros(size(p));
for k = 1:numel(p)
    pk = p(k);
    dfk = df(k);
    if pk <= 0 || pk >= 1
        error('ed_dist_tinv:badP', 'p must be strictly between 0 and 1.');
    end
    if pk == 0.5
        x(k) = 0;
        continue;
    end

    % Bracket the root of f(x) = ed_dist_tcdf(x,dfk) - pk. The t CDF is
    % strictly increasing, so any bracket with f(lo)<0<f(hi) works;
    % doubling the bound is guaranteed to find one since t has heavier
    % tails than a step function but is still a proper CDF (->0, ->1).
    lo = -1; hi = 1;
    while ed_dist_tcdf(lo, dfk) > pk
        lo = lo * 2;
    end
    while ed_dist_tcdf(hi, dfk) < pk
        hi = hi * 2;
    end

    for iter = 1:200
        mid = 0.5 * (lo + hi);
        fm = ed_dist_tcdf(mid, dfk) - pk;
        if abs(fm) < 1e-12 || (hi - lo) < 1e-12
            lo = mid; hi = mid;
            break;
        end
        if fm > 0
            hi = mid;
        else
            lo = mid;
        end
    end
    x(k) = 0.5 * (lo + hi);
end

end
