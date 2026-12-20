function P = ed_recover_dispatch(X, T, Pmin_eff, NG)
%ED_RECOVER_DISPATCH Convert an optimized transportation allocation X back
%into a generator dispatch vector P (MW).
P = Pmin_eff(:);
usedPerRow = sum(X(:, ~T.isDummyCol), 2);

for r = 1:length(T.rowGen)
    g = T.rowGen(r);
    P(g) = P(g) + usedPerRow(r);
end

P = P(:);

if length(P) ~= NG
    error('ed_recover_dispatch:sizeMismatch', 'Recovered dispatch size mismatch.');
end

end
