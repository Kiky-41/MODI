function X = ed_init_population(NP, Pmin_eff, Pmax_eff, Pd)
%ED_INIT_POPULATION Random feasible-box initial population (NP x NG),
%repaired onto the power-balance equality constraint.
NG = length(Pmin_eff);
lo = Pmin_eff(:).';
hi = Pmax_eff(:).';
X = lo + rand(NP, NG) .* (hi - lo);
X = ed_repair_population(X, Pd, Pmin_eff, Pmax_eff);
end
