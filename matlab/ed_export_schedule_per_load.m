function ed_export_schedule_per_load(outDir, systemLabel, methods, unit_data, load_demand, methodOpts, commitMask, unitNumbers)
%ED_EXPORT_SCHEDULE_PER_LOAD Export, for every requested method, ONE
%deterministic (unperturbed, opts.seed=0) 24-hour generation SCHEDULE --
%dispatched power per unit per hour, alongside per-hour COST and the
%hour's LOAD DEMAND -- to a single multi-sheet .xlsx workbook (CSV
%fallback if 'table'/writetable is unavailable, e.g. plain GNU Octave;
%same fallback pattern as ed_export_analysis.m / generate_convergence_
%boxplot.m elsewhere in this package).
%
%   ED_EXPORT_SCHEDULE_PER_LOAD(outDir, systemLabel, methods, unit_data, ...
%       load_demand, methodOpts, commitMask, unitNumbers)
%
%   Added so the reference (paper-style, single-schedule) dispatch this
%   codebase produces for the 109-unit / 24-hour Orero & Irving (1997)
%   benchmark (main_experiment_110unit.m) can be checked hour-by-hour,
%   unit-by-unit directly against that paper's own Table A.2 (unit
%   commitment / dispatch layout: rows = unit, columns = hour) instead of
%   only the aggregate statistical exports (*_A_PerHour_*, *_B_MultiRun_*)
%   ed_run_full_analysis.m already writes. Unlike those, which average
%   over many perturbed-load trials for statistical testing, THIS export
%   is a single deterministic run on the system's own published
%   (unperturbed) load_demand -- i.e. the same load scenario the source
%   paper itself dispatches -- so it is the correct one to line up
%   side-by-side against the paper's own tables.
%
%   outDir       : directory to write the workbook / CSV fallback files to
%   systemLabel  : short string used as the export filename prefix, e.g.
%                  'ORERO110' (matches ed_run_full_analysis.m's convention)
%   methods      : cellstr of method display names, e.g.
%                  {'VAM-MODI','NWC-MODI','PSO','ABC','GWO','ACO','BA'}
%   unit_data    : NG x 7 matrix, ed_system_data*.m convention
%                  [a, b, c, Pmin, Pmax, RampUp, RampDown]
%   load_demand  : NT x 1 (or 1 x NT) load per hour -- pass the system's
%                  own UNPERTURBED load_demand (e.g. ed_system_data_110unit's
%                  Table A.3 column) so this export is directly comparable
%                  to the source paper's own dispatch, not one arbitrary
%                  perturbed trial
%   methodOpts   : struct keyed by ed_field_name(method) -> opts struct,
%                  same convention/contents as config.methodOpts elsewhere
%                  (population sizes, VAM-MODI/NWC-MODI block sizes, ...).
%                  opts.seed is forced to 0 here regardless of what is
%                  passed in, for a single reproducible reference run.
%   commitMask   : NG x NT logical, or [] (default: every unit committed
%                  every hour) -- forwarded to ed_method_*.m exactly as in
%                  ed_run_experiment.m; pass the system's own commitMask
%                  (e.g. ed_system_data_110unit's Table A.2 schedule) for
%                  unit-commitment benchmark systems.
%   unitNumbers  : NG x 1 (or 1 x NG), the ORIGINAL unit numbers to label
%                  rows with (default: 1:NG). Needed for the 109-unit
%                  system specifically, since Unit 51 is excluded (see
%                  ed_system_data_110unit.m's header) and every OTHER
%                  original Orero & Irving unit number must still be used
%                  as the row label so rows line up against the paper's
%                  own Table A.1/A.2 unit numbering, not a renumbered 1:109.
%
%   Workbook layout (one sheet per method, name 'Sched_<ed_field_name>'):
%     Row (label)              | Hour1 | Hour2 | ... | HourNT
%     ------------------------ +-------+-------+-----+-------
%     Unit<origNum> (one row per unit, dispatched MW; 0/blank if that
%                    unit was not committed that hour)
%     ...
%     CommittedUnits            (count of committed units that hour)
%     TotalGeneration_MW        (sum of the unit rows above)
%     LoadDemand_MW             (this function's load_demand input)
%     HourlyCost                (R.Cost_total(t) as returned by
%                                ed_run_horizon.m -- see that file's header
%                                for the /1000 scaling convention already
%                                baked in; NOT re-scaled here)
%     CumulativeCost            (running sum of HourlyCost, so the last
%                                column is that method's total daily cost)
%
%   Plus one 'Summary_AllMethods' sheet: Method, TotalDailyCost,
%   MeanHourlyCost, MinHourlyCost, MaxHourlyCost -- a quick side-by-side
%   check against the source paper's own reported daily-cost totals
%   (see ed_system_data_110unit.m's header for the cross-validation
%   figures this package already established for this system).

if nargin < 6 || isempty(methodOpts), methodOpts = struct(); end
if nargin < 7, commitMask = []; end

NG = size(unit_data, 1);
load_demand = load_demand(:);
NT = numel(load_demand);

if nargin < 8 || isempty(unitNumbers)
    unitNumbers = (1:NG)';
else
    unitNumbers = unitNumbers(:);
end
if numel(unitNumbers) ~= NG
    error('ed_export_schedule_per_load:unitNumbersMismatch', ...
        'unitNumbers has %d entries but unit_data has %d rows.', numel(unitNumbers), NG);
end

if ~exist(outDir, 'dir'), mkdir(outDir); end

hourHeaders = arrayfun(@(h) sprintf('Hour%d', h), 1:NT, 'UniformOutput', false);
unitLabels  = arrayfun(@(u) sprintf('Unit%d', u), unitNumbers, 'UniformOutput', false);
rowLabels   = [unitLabels(:); {'CommittedUnits'; 'TotalGeneration_MW'; 'LoadDemand_MW'; 'HourlyCost_kUSD'; 'CumulativeCost_kUSD'}];

xlsxFile = fullfile(outDir, [systemLabel '_Schedule_PerLoad.xlsx']);
if exist(xlsxFile, 'file'), delete(xlsxFile); end

useTable = exist('table', 'class') == 8 || exist('table', 'file') > 0;
anyXlsxSheetWritten = false;

summary = struct('Method', {}, 'TotalDailyCost_kUSD', {}, 'MeanHourlyCost_kUSD', {}, 'MinHourlyCost_kUSD', {}, 'MaxHourlyCost_kUSD', {});

for mi = 1:numel(methods)
    methodName = methods{mi};
    fieldName = ed_field_name(methodName);

    if isfield(methodOpts, fieldName)
        opts = methodOpts.(fieldName);
    else
        opts = struct();
    end
    opts.seed = 0; % single deterministic reference schedule, independent of any experiment trial numbering

    fn = ed_method_fn(methodName);
    fprintf('%s: computing reference dispatch schedule for %s ...\n', systemLabel, methodName);
    R = fn(unit_data, load_demand, opts, commitMask);

    dataMat = nan(numel(rowLabels), NT);
    dataMat(1:NG, :) = R.P_result;
    if isfield(R, 'n_committed_per_hour')
        dataMat(NG+1, :) = R.n_committed_per_hour;
    else
        dataMat(NG+1, :) = NG;
    end
    dataMat(NG+2, :) = sum(R.P_result, 1);
    dataMat(NG+3, :) = load_demand(:)';
    dataMat(NG+4, :) = R.Cost_total;
    dataMat(NG+5, :) = cumsum(R.Cost_total);
    
    CostByUnitMat = nan(NG, NT);
    if isfield(R, 'CostByUnit')
        CostByUnitMat = R.CostByUnit;
    end

    sheetName = sprintf('Sched_%s', fieldName);
    if numel(sheetName) > 31, sheetName = sheetName(1:31); end % Excel sheet-name length limit

    wroteThisSheet = false;
    if useTable
        try
            T = array2table(dataMat, 'RowNames', rowLabels, 'VariableNames', hourHeaders);
            writetable(T, xlsxFile, 'Sheet', sheetName, 'WriteRowNames', true);
            wroteThisSheet = true;
            anyXlsxSheetWritten = true;
        catch err
            fprintf('  (schedule xlsx export failed for %s: %s -- writing CSV fallback)\n', methodName, err.message);
        end
    end
    if ~wroteThisSheet
        ed_write_csv_table(fullfile(outDir, sprintf('%s_schedule_%s.csv', systemLabel, fieldName)), ...
            [{'Row'}, hourHeaders], [rowLabels, num2cell(dataMat)]);
    end

    costRowLabels = [unitLabels(:); {'HourlyCost_kUSD'; 'CumulativeCost_kUSD'}];
    costData = nan(numel(costRowLabels), NT);
    costData(1:NG, :) = CostByUnitMat;
    cumCost = cumsum(R.Cost_total)';
    costData(NG+1, :) = R.Cost_total;
    costData(NG+2, :) = cumCost(:)';
    
    wroteCostSheet = false;
    if useTable
        try
            TC = array2table(costData, 'RowNames', costRowLabels, 'VariableNames', hourHeaders);
            costSheetName = sprintf('Cost_%s', fieldName);
            if numel(costSheetName) > 31, costSheetName = costSheetName(1:31); end
            writetable(TC, xlsxFile, 'Sheet', costSheetName, 'WriteRowNames', true);
            wroteCostSheet = true;
            anyXlsxSheetWritten = true;
        catch err
            fprintf('  (cost-per-unit xlsx export failed for %s: %s -- writing CSV fallback)\n', methodName, err.message);
        end
    end
    if ~wroteCostSheet
        ed_write_csv_table(fullfile(outDir, sprintf('%s_costperunit_%s.csv', systemLabel, fieldName)), ...
            [{'Row'}, hourHeaders], [costRowLabels, num2cell(costData)]);
    end

    totalDaily = sum(R.Cost_total);
    summary(end+1).Method = methodName; %#ok<AGROW>
    summary(end).TotalDailyCost_kUSD = totalDaily;
    summary(end).MeanHourlyCost_kUSD = mean(R.Cost_total);
    summary(end).MinHourlyCost_kUSD = min(R.Cost_total);
    summary(end).MaxHourlyCost_kUSD = max(R.Cost_total);

    if ~exist('allMethodHourlyCost', 'var')
        allMethodHourlyCost = zeros(numel(methods), NT);
    end
    allMethodHourlyCost(mi, :) = R.Cost_total;

    fprintf('  %-10s total daily cost = %.4f kUSD (x1000 = %.2f USD)\n', methodName, totalDaily, totalDaily*1000);
end

wroteSummaryXlsx = false;
if useTable && anyXlsxSheetWritten
    try
        summaryTable = struct2table(summary);
        writetable(summaryTable, xlsxFile, 'Sheet', 'Summary_AllMethods');
        wroteSummaryXlsx = true;
    catch err
        fprintf('  (schedule summary xlsx export failed: %s -- writing CSV fallback)\n', err.message);
    end
end
if ~wroteSummaryXlsx
    [h, r] = ed_structarray_to_rows(summary);
    ed_write_csv_table(fullfile(outDir, [systemLabel '_schedule_summary.csv']), h, r);
end

wroteHourlyXlsx = false;
hourlySheetName = 'CostPerHour_kUSD_PerLoad';
if numel(hourlySheetName) > 31, hourlySheetName = hourlySheetName(1:31); end
if useTable && anyXlsxSheetWritten
    try
        HH = cell2table([{'LoadDemand_MW'}; methods(:)], 'VariableNames', {'Method'});
        HH.LoadDemand_MW = load_demand(:);
        for mi = 1:numel(methods)
            HH.(methods{mi}) = allMethodHourlyCost(mi, :)';
        end
        writetable(HH, xlsxFile, 'Sheet', hourlySheetName);
        wroteHourlyXlsx = true;
    catch err
        fprintf('  (per-hour cost comparison xlsx export failed: %s -- writing CSV fallback)\n', err.message);
    end
end
if ~wroteHourlyXlsx
    hourlyHeader = [{'Hour', 'LoadDemand_MW'}, methods(:)'];
    hourlyRow = cell(NT, numel(methods)+2);
    for h = 1:NT
        hourlyRow{h, 1} = h;
        hourlyRow{h, 2} = load_demand(h);
        for mi = 1:numel(methods)
            hourlyRow{h, 2+mi} = allMethodHourlyCost(mi, h);
        end
    end
    ed_write_csv_table(fullfile(outDir, [systemLabel '_CostPerHour_kUSD_PerLoad.csv']), hourlyHeader, hourlyRow);
end

if anyXlsxSheetWritten
    fprintf('\n%s: per-load generation schedule + cost written to %s\n', systemLabel, xlsxFile);
else
    fprintf('\n%s: per-load generation schedule + cost written as CSV files under %s\n', systemLabel, outDir);
    fprintf('  (xlsx skipped: table/writetable not available in this MATLAB/Octave install)\n');
end

end
