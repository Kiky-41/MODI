function dz = ed_stat_cohens_dz(x, y)
%ED_STAT_COHENS_DZ Cohen's d_z effect size for a PAIRED comparison
%(x_i, y_i): dz = mean(diff) / std(diff), the standard effect-size
%measure to report alongside a paired t-test / Wilcoxon signed-rank test.
d = x(:) - y(:);
sdv = std(d);
if sdv == 0
    dz = 0;
else
    dz = mean(d) / sdv;
end
end
