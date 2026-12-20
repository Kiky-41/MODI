function x = ed_dist_norminv(p)
%ED_DIST_NORMINV Inverse standard normal CDF (quantile function), via the
%inverse error function erfinv (base MATLAB/Octave, no toolbox needed).
x = sqrt(2) .* erfinv(2 .* p - 1);
end
