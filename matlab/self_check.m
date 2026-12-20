function self_check()
%SELF_CHECK Runnable MATLAB/Octave smoke test using synthetic data only.
results = run_synthetic_example();
[unit_data, load_demand] = ed_example_system();
methods = {'VAM_MODI', 'NWC_MODI'};
for k = 1:numel(methods)
    R = results.(methods{k});
    assert(all(size(R.P_result) == [size(unit_data, 1), numel(load_demand)]));
    assert(max(abs(sum(R.P_result, 1)' - load_demand)) < 1e-4);
    assert(all(all(R.P_result >= unit_data(:,4) - 1e-6)));
    assert(all(all(R.P_result <= unit_data(:,5) + 1e-6)));
    assert(all(isfinite(R.Cost_total)));
end
relative_gap = abs(sum(results.VAM_MODI.Cost_total) - ...
                   sum(results.NWC_MODI.Cost_total)) / ...
               max(1, abs(sum(results.VAM_MODI.Cost_total)));
assert(relative_gap < 1e-8);
fprintf('self_check passed (relative method gap %.3g).\n', relative_gap);
end
