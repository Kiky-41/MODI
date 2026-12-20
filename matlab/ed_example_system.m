function [unit_data, load_demand] = ed_example_system()
%ED_EXAMPLE_SYSTEM Small synthetic system for examples and smoke tests.
% Columns: [a, b, c, Pmin, Pmax, RampUp, RampDown].
% Values are invented and do not reproduce any study dataset.
unit_data = [
    100, 8.0, 0.010, 20, 120, 100, 100;
     80, 9.0, 0.015, 15, 100,  85,  85;
     60, 9.5, 0.020, 10,  80,  70,  70
];
load_demand = [150; 180; 210];
end
