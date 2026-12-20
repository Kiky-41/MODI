function Xrep = ed_repair_population(X, Pd, Pmin_eff, Pmax_eff)
%ED_REPAIR_POPULATION Row-wise repair of an (NP x NG) population matrix so
%every candidate dispatch satisfies sum(P)=Pd within [Pmin_eff,Pmax_eff].
%Shared equality-constraint repair operator used by PSO, ABC and GWO (each
%candidate solution is otherwise just an unconstrained point in box
%bounds; this projects it back onto the feasible hyperplane, exactly the
%same principled repair as ed_rebalance already used to lightly clean up
%the transportation-based methods' output).
[NP, ~] = size(X);
Xrep = X;
for i = 1:NP
    Xrep(i,:) = ed_rebalance(X(i,:).', Pd, Pmin_eff, Pmax_eff).';
end
end
