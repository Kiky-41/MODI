function [W, pValue] = ed_stat_shapiro_wilk(x)
%ED_STAT_SHAPIRO_WILK Shapiro-Wilk normality test, W statistic and p-value,
%implemented from scratch (Royston's 1992 approximation, algorithm AS
%R94 -- the same method used by R's shapiro.test and SciPy's
%scipy.stats.shapiro) so it needs no Statistics Toolbox. Valid for
%3 <= n <= 5000.
%
%   [W, pValue] = ED_STAT_SHAPIRO_WILK(x)
%   H0: x is drawn from a normal distribution. Small pValue => reject
%   normality.

x = sort(x(:));
n = numel(x);

if n < 3
    error('ed_stat_shapiro_wilk:tooFewSamples', 'Shapiro-Wilk requires n>=3.');
end

i = (1:n).';
m = ed_dist_norminv((i - 3/8) / (n + 1/4));
ssm = sum(m.^2);

a = zeros(n, 1);

if n == 3
    a(1) = sqrt(0.5);
    a(3) = -sqrt(0.5);
    a(2) = 0;
else
    u = 1 / sqrt(n);

    an = -2.706056*u^5 + 4.434685*u^4 - 2.071190*u^3 - 0.147981*u^2 + 0.221157*u + m(n)/sqrt(ssm);
    an1 = -3.582633*u^5 + 5.682633*u^4 - 1.752461*u^3 - 0.293762*u^2 + 0.042981*u + m(n-1)/sqrt(ssm);

    if n <= 5
        phi = (ssm - 2*m(n)^2) / (1 - 2*an^2);
        a(n) = an;
        a(1) = -an;
        for k = 2:(n-1)
            a(k) = m(k) / sqrt(phi);
        end
    else
        phi = (ssm - 2*m(n)^2 - 2*m(n-1)^2) / (1 - 2*an^2 - 2*an1^2);
        a(n) = an;
        a(n-1) = an1;
        a(1) = -an;
        a(2) = -an1;
        for k = 3:(n-2)
            a(k) = m(k) / sqrt(phi);
        end
    end
end

xbar = mean(x);
num = (sum(a .* x))^2;
den = sum((x - xbar).^2);
W = num / den;
W = min(1, max(eps, W));

if n == 3
    pValue = (6/pi) * (asin(sqrt(W)) - asin(sqrt(0.75)));
    pValue = min(1, max(0, pValue));
elseif n <= 11
    g = -2.273 + 0.459*n;
    mu = 0.5440 - 0.39978*n + 0.025054*n^2 - 0.0006714*n^3;
    sigma = exp(1.3822 - 0.77857*n + 0.062767*n^2 - 0.0020322*n^3);
    z = (-log(g - log(1 - W)) - mu) / sigma;
    pValue = 1 - ed_dist_normcdf(z);
else
    lnn = log(n);
    mu = -1.5861 - 0.31082*lnn - 0.083751*lnn^2 + 0.0038915*lnn^3;
    sigma = exp(-0.4803 - 0.082676*lnn + 0.0030302*lnn^2);
    z = (log(1 - W) - mu) / sigma;
    pValue = 1 - ed_dist_normcdf(z);
end

pValue = min(1, max(0, pValue));

end
