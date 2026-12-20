function p = ed_dist_fcdf(x, d1, d2)
%ED_DIST_FCDF F-distribution CDF via the regularized incomplete beta
%function betainc (base MATLAB/Octave, no toolbox required):
%   P(F<=x) = betainc(d1*x/(d1*x+d2), d1/2, d2/2)   for x>=0
p = zeros(size(x));
pos = x >= 0;
z = (d1 .* x(pos)) ./ (d1 .* x(pos) + d2);
p(pos) = betainc(z, d1/2, d2/2);
end
