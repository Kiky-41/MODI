function val = ed_total_cost(a, b, c, P)
%ED_TOTAL_COST Total system cost sum(F_i(P_i)) for a dispatch vector P.
val = sum(a + b .* P + c .* P.^2);
end
