function F = ed_fitness_population(X, a, b, c)
%ED_FITNESS_POPULATION Vectorized total generation cost sum(a+b*P+c*P^2)
%for every row (candidate dispatch) of an (NP x NG) population matrix X.
F = sum(a) + X * b(:) + (X.^2) * c(:);
end
