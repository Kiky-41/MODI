function lambda = ed_estimate_lambda(b, c, P, Pmin_eff, Pmax_eff)
%ED_ESTIMATE_LAMBDA Estimate the system marginal cost (lambda) as the
%median incremental cost of units operating strictly between their limits.
MC = b + 2 * c .* P;
active = (P > Pmin_eff + 1e-6) & (P < Pmax_eff - 1e-6);

if any(active)
    lambda = median(MC(active));
else
    lambda = median(MC);
end
end
