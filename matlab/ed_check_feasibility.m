function ed_check_feasibility(P, Pd, Pmin_eff, Pmax_eff, t)
%ED_CHECK_FEASIBILITY Raise an error if a dispatch vector violates box
%limits or the power-balance equality constraint for hour t.
if any(P < Pmin_eff - 1e-6)
    error('ed_check_feasibility:belowPmin', 'Hour %d: dispatch below Pmin_eff.', t);
end
if any(P > Pmax_eff + 1e-6)
    error('ed_check_feasibility:abovePmax', 'Hour %d: dispatch above Pmax_eff.', t);
end
if abs(sum(P) - Pd) > 1e-4
    error('ed_check_feasibility:balance', ...
        'Hour %d: power balance violated. Mismatch = %.8f MW', t, sum(P) - Pd);
end
end
