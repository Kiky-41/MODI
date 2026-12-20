function W = ed_stat_kendalls_w(friedmanResult)
%ED_STAT_KENDALLS_W Kendall's coefficient of concordance W, the standard
%effect-size measure for the Friedman test: W = chi2_Friedman / (n*(k-1)),
%in [0,1] (0 = no agreement between methods' rankings across
%hours/trials, 1 = perfect agreement).
n = friedmanResult.n;
k = friedmanResult.k;
W = friedmanResult.chi2 / (n * (k - 1));
W = min(1, max(0, W));
end
