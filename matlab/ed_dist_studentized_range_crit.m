function qCrit = ed_dist_studentized_range_crit(k, df, alpha)
%ED_DIST_STUDENTIZED_RANGE_CRIT Critical value q_{alpha,k,df} of the
%studentized range distribution such that P(Q<=q_crit) = 1-alpha, found
%by bisection on ed_dist_studentized_range_cdf.

lo = 0.01;
hi = 20;

% Expand hi if needed (should not normally trigger for typical k,df,alpha)
while ed_dist_studentized_range_cdf(hi, k, df) < (1 - alpha) && hi < 200
    hi = hi * 1.5;
end

for it = 1:60
    mid = 0.5 * (lo + hi);
    p = ed_dist_studentized_range_cdf(mid, k, df);
    if p < (1 - alpha)
        lo = mid;
    else
        hi = mid;
    end
end

qCrit = 0.5 * (lo + hi);

end
