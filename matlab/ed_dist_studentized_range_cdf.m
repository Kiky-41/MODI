function p = ed_dist_studentized_range_cdf(q, k, df)
%ED_DIST_STUDENTIZED_RANGE_CDF CDF of the studentized range statistic Q
%for k groups and df error/reference degrees of freedom (df=Inf allowed).
%Needed for Tukey's HSD (finite df, from the ANOVA residual) and for the
%Nemenyi post-hoc test (conventionally df=Inf, i.e. known variance / large
%-sample normal approximation). Implemented from first principles via
%numerical integration (fixed-grid trapezoidal rule with trapz, a base
%MATLAB/Octave function) so it needs no Statistics Toolbox:
%
%   "Known variance" case:
%     F_Q(q;k) = k * INTEGRAL phi(z) * [Phi(z) - Phi(z-q)]^(k-1) dz
%   Finite-df case (S = sqrt(chi2_df/df), the usual studentized scaling):
%     F_Q(q;k,df) = INTEGRAL f_S(s) * F_Q(q*s;k) ds ,  s in (0, inf)
%   with f_S the density of S (scaled chi distribution with df d.o.f.).
%
%   q must be a scalar; k, df are scalars.

if q <= 0
    p = 0;
    return;
end

zGrid = linspace(-9, 9, 1801);
phi = exp(-zGrid.^2 / 2) / sqrt(2*pi);
Phi = ed_dist_normcdf(zGrid);

if isinf(df)
    p = local_inner_FQ(q, k, zGrid, phi, Phi);
    return;
end

sGrid = linspace(1e-4, 6, 401);
logfS = log(2) + (df/2) .* log(df/2) - gammaln(df/2) + (df-1) .* log(sGrid) - (df/2) .* sGrid.^2;
fS = exp(logfS);

vals = zeros(size(sGrid));
for ii = 1:numel(sGrid)
    vals(ii) = local_inner_FQ(q * sGrid(ii), k, zGrid, phi, Phi);
end

p = trapz(sGrid, fS .* vals);
p = min(1, max(0, p));

end

function p = local_inner_FQ(q, k, zGrid, phi, Phi)
Phi_shift = ed_dist_normcdf(zGrid - q);
integrand = phi .* max(0, Phi - Phi_shift).^(k-1);
p = k * trapz(zGrid, integrand);
p = min(1, max(0, p));
end
