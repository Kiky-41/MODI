function fn = ed_method_fn(name)
%ED_METHOD_FN Map a method name string to its ed_method_* function handle.
switch name
    case 'VAM-MODI'
        fn = @ed_method_vam_modi;
    case 'NWC-MODI'
        fn = @ed_method_nwc_modi;
    case 'PSO'
        fn = @ed_method_pso;
    case 'ABC'
        fn = @ed_method_abc;
    case 'GWO'
        fn = @ed_method_gwo;
    case 'ACO'
        fn = @ed_method_aco;
    case 'BA'
        fn = @ed_method_ba;
    otherwise
        error('ed_method_fn:unknown', 'Unknown method name: %s', name);
end
end
