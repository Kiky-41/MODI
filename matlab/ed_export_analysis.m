function ed_export_analysis(outDir, tag, methods, Desc, SWTable, ANOVA, Tukey, Fr, KendallW, Nemenyi, Pairwise, Summary)
%ED_EXPORT_ANALYSIS Write every statistical result table for one
%experimental design (tag = 'A_PerHour' or 'B_MultiRun') to CSV files
%(base fopen/fprintf only -- see ed_write_csv_table.m -- so this runs
%identically in MATLAB and Octave; CSV opens natively in Excel). If
%MATLAB's writetable is available (base MATLAB, no toolbox), the same
%tables are ALSO combined into one multi-sheet .xlsx workbook as a
%convenience; this step is skipped (not an error) where writetable is
%unavailable, e.g. in Octave without extra packages.

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

% ---- Descriptive statistics ----
[h, r] = ed_structarray_to_rows(Desc);
ed_write_csv_table(fullfile(outDir, [tag '_descriptive.csv']), h, r);

% ---- Shapiro-Wilk ----
[h, r] = ed_structarray_to_rows(SWTable);
ed_write_csv_table(fullfile(outDir, [tag '_shapiro_wilk.csv']), h, r);

% ---- One-way ANOVA (omnibus line + per-group means) ----
omnibus.methods = strjoin(methods, ' | ');
omnibus.dfB = ANOVA.dfB;
omnibus.dfW = ANOVA.dfW;
omnibus.F = ANOVA.F;
omnibus.pValue = ANOVA.pValue;
omnibus.etaSquared = ANOVA.etaSquared;
omnibus.omegaSquared = ANOVA.omegaSquared;
[h, r] = ed_structarray_to_rows(omnibus);
ed_write_csv_table(fullfile(outDir, [tag '_anova_omnibus.csv']), h, r);

groupTable = struct('method', methods(:), 'n', num2cell(ANOVA.groupN), 'mean', num2cell(ANOVA.groupMeans));
[h, r] = ed_structarray_to_rows(groupTable);
ed_write_csv_table(fullfile(outDir, [tag '_anova_group_means.csv']), h, r);

% ---- Tukey HSD ----
[h, r] = ed_structarray_to_rows(Tukey);
ed_write_csv_table(fullfile(outDir, [tag '_tukey_hsd.csv']), h, r);

% ---- Friedman + Kendall's W ----
friedmanSummary.n_blocks = Fr.n;
friedmanSummary.k_methods = Fr.k;
friedmanSummary.chi2 = Fr.chi2;
friedmanSummary.chi2_uncorrected = Fr.chi2_uncorrected;
friedmanSummary.df = Fr.df;
friedmanSummary.pValue = Fr.pValue;
friedmanSummary.KendallsW = KendallW;
[h, r] = ed_structarray_to_rows(friedmanSummary);
ed_write_csv_table(fullfile(outDir, [tag '_friedman_summary.csv']), h, r);

rankTable = struct('method', Fr.methodNames(:), 'rankSum', num2cell(Fr.rankSums(:)), 'meanRank', num2cell(Fr.meanRanks(:)));
[h, r] = ed_structarray_to_rows(rankTable);
ed_write_csv_table(fullfile(outDir, [tag '_friedman_mean_ranks.csv']), h, r);

% ---- Nemenyi post-hoc ----
[h, r] = ed_structarray_to_rows(Nemenyi);
ed_write_csv_table(fullfile(outDir, [tag '_nemenyi.csv']), h, r);

% ---- Pairwise paired t-test / Wilcoxon detail ----
[h, r] = ed_structarray_to_rows(Pairwise);
ed_write_csv_table(fullfile(outDir, [tag '_pairwise_detail.csv']), h, r);

% ---- Compact "Metric" summary table (matches the requested report format) ----
metricNames = { ...
    'Total Pairwise Comparisons'; ...
    'Significant (Paired t-test)'; ...
    'Significant (Wilcoxon Signed-Rank Test)'; ...
    'Significant (Holm Correction)'; ...
    'Significant (False Discovery Rate)'; ...
    'Average Cohen''s dz'; ...
    'Maximum Cohen''s dz'; ...
    'Minimum Cohen''s dz' ...
    };
metricValues = { ...
    Summary.TotalPairwiseComparisons; ...
    Summary.Significant_PairedTTest; ...
    Summary.Significant_WilcoxonSignedRank; ...
    Summary.Significant_HolmCorrection; ...
    Summary.Significant_FalseDiscoveryRate; ...
    Summary.AverageCohensDz; ...
    Summary.MaximumCohensDz; ...
    Summary.MinimumCohensDz ...
    };
ed_write_csv_table(fullfile(outDir, [tag '_summary_metric_table.csv']), {'Metric', 'Value'}, [metricNames, metricValues]);
metricTable = struct('Metric', metricNames, 'Value', metricValues);

% ---- Optional bonus: combine into one .xlsx workbook if writetable exists ----
if exist('writetable', 'file') == 2 || exist('writetable', 'builtin')
    try
        xlsxFile = fullfile(outDir, [tag '_full_report.xlsx']);
        if exist(xlsxFile, 'file'), delete(xlsxFile); end
        local_write_sheet(xlsxFile, 'Descriptive', Desc);
        local_write_sheet(xlsxFile, 'ShapiroWilk', SWTable);
        local_write_sheet(xlsxFile, 'ANOVA_Omnibus', omnibus);
        local_write_sheet(xlsxFile, 'ANOVA_GroupMeans', groupTable);
        local_write_sheet(xlsxFile, 'TukeyHSD', Tukey);
        local_write_sheet(xlsxFile, 'Friedman_Summary', friedmanSummary);
        local_write_sheet(xlsxFile, 'Friedman_MeanRanks', rankTable);
        local_write_sheet(xlsxFile, 'Nemenyi', Nemenyi);
        local_write_sheet(xlsxFile, 'Pairwise_Detail', Pairwise);
        local_write_sheet(xlsxFile, 'Summary_Metric', metricTable);
    catch ME
        warning('ed_export_analysis:xlsxSkipped', ...
            'Could not write combined .xlsx workbook (%s); CSV files were still written.', ME.message);
    end
end

end

function local_write_sheet(xlsxFile, sheetName, S)
tb = struct2table(S);
writetable(tb, xlsxFile, 'Sheet', sheetName);
end
