function val = ed_quad_cost(a, b, c, P)
%ED_QUAD_COST Benchmark quadratic generator cost F(P) = a + b*P + c*P^2 (elementwise).
val = a + b .* P + c .* P.^2;
end
