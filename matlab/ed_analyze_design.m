function Result = ed_analyze_design(dataStruct, methodOrder, alpha)
%ED_ANALYZE_DESIGN Run the full requested statistical battery --
%descriptive statistics, Shapiro-Wilk normality, One-Way ANOVA + effect
%size (eta^2/omega^2), Tukey's HSD, Friedman test, Kendall's W, Nemenyi
%post-hoc, and pairwise paired t-test/Wilcoxon with Holm/FDR correction
%-- on one aligned (n x k) sample design (dataStruct: equal-length vector
%per method, keyed by ed_field_name(method)).
if nargin < 3, alpha = 0.05; end

Result.methods = methodOrder;
Result.alpha = alpha;

Result.Descriptive = ed_stat_descriptive(dataStruct, methodOrder);
Result.ShapiroWilk = ed_stat_shapiro_table(dataStruct, methodOrder, alpha);
Result.ANOVA = ed_stat_anova1(dataStruct, methodOrder);
Result.TukeyHSD = ed_stat_tukey_hsd(dataStruct, methodOrder, Result.ANOVA, alpha);

M = ed_stat_build_matrix(dataStruct, methodOrder);
Result.Friedman = ed_stat_friedman(M, methodOrder);
Result.KendallsW = ed_stat_kendalls_w(Result.Friedman);
Result.Nemenyi = ed_stat_nemenyi(Result.Friedman, alpha);

Result.Pairwise = ed_stat_pairwise_detail(dataStruct, methodOrder, alpha);
Result.Summary = ed_stat_pairwise_summary(Result.Pairwise);

end
