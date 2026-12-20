function p = ed_dist_tcdf(x, df)
%ED_DIST_TCDF Student's t CDF via the regularized incomplete beta function
%betainc (base MATLAB/Octave, no Statistics Toolbox required):
%   P(T<=x) = 1 - 0.5*betainc(df/(df+x^2), df/2, 1/2)   for x>=0
%   P(T<=x) = 0.5*betainc(df/(df+x^2), df/2, 1/2)        for x<0
p = zeros(size(x));
ib = betainc(df ./ (df + x.^2), df/2, 0.5);
pos = x >= 0;
p(pos)  = 1 - 0.5 .* ib(pos);
p(~pos) = 0.5 .* ib(~pos);
end
