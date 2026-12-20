function p = ed_dist_normcdf(x)
%ED_DIST_NORMCDF Standard normal CDF, implemented via erf (a base
%MATLAB/Octave function, not part of any toolbox) so the whole statistics
%module has zero toolbox dependency.
p = 0.5 * (1 + erf(x ./ sqrt(2)));
end
