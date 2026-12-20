function p = ed_dist_chi2cdf(x, df)
%ED_DIST_CHI2CDF Chi-square CDF via the regularized lower incomplete
%gamma function gammainc (base MATLAB/Octave, no toolbox required):
%   P(X<=x) = gammainc(x/2, df/2)
p = zeros(size(x));
pos = x >= 0;
p(pos) = gammainc(x(pos) ./ 2, df / 2);
end
