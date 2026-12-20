function results = run_synthetic_example()
%RUN_SYNTHETIC_EXAMPLE Compare transportation initializations on public synthetic data.
[unit_data, load_demand] = ed_example_system();
opts = struct('genBlockMW_default', 10, 'genBlockMW_fine', 5, ...
              'demandBlockMW', 25, 'maxModiIter', 5000);
results.VAM_MODI = ed_method_vam_modi(unit_data, load_demand, opts);
results.NWC_MODI = ed_method_nwc_modi(unit_data, load_demand, opts);

fprintf('Synthetic example: total cost over %d periods\n', numel(load_demand));
fprintf('  VAM-MODI: %.6f\n', sum(results.VAM_MODI.Cost_total));
fprintf('  NWC-MODI: %.6f\n', sum(results.NWC_MODI.Cost_total));
end
