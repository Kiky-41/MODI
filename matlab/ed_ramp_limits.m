function [Pmin_eff, Pmax_eff, status, nBindingLower, nBindingUpper] = ed_ramp_limits(Pmin, Pmax, P_prev, RU, RD, Pd)
%ED_RAMP_LIMITS Effective per-hour generation limits after applying ramp
%constraints relative to the previous hour's dispatch. If the ramp-limited
%band cannot meet demand Pd, ramp constraints are relaxed for that hour
%(status = "Ramp relaxed"), matching the original ED_VAM_MODI / ED_NWC_MODI
%behaviour so all methods share identical feasibility handling.
%
%   [Pmin_eff, Pmax_eff, status, nBindingLower, nBindingUpper] = ...
%       ED_RAMP_LIMITS(Pmin, Pmax, P_prev, RU, RD, Pd)
%
%   nBindingLower, nBindingUpper (added in response to a reviewer request
%   for ramp-constraint binding statistics, rather than only the coarse
%   per-hour Normal/Ramp-relaxed status): counts, among the NG units, of
%   how many have their EFFECTIVE lower bound raised above the unit's
%   absolute Pmin by the ramp-down limit (Pmin_eff > Pmin, i.e. the unit's
%   ramp-down constraint is actually binding this hour) and how many have
%   their effective upper bound lowered below Pmax by the ramp-up limit
%   (Pmax_eff < Pmax). Both are always returned as 0 for every unit when
%   status is "Ramp relaxed", since in that case the absolute [Pmin,Pmax]
%   box is used directly and no ramp constraint is active for that hour.
%   This lets a caller (ed_run_horizon.m) build an honest per-hour and
%   per-experiment tally of how often ramp limits actually constrain the
%   dispatch, rather than treating "Normal" as if it meant "ramp limits
%   played no role."

Pmin_eff = max(Pmin, P_prev - RD);
Pmax_eff = min(Pmax, P_prev + RU);

if sum(Pmin_eff) - Pd > 1e-6 || sum(Pmax_eff) + 1e-6 < Pd
    Pmin_eff = Pmin;
    Pmax_eff = Pmax;
    status = 'Ramp relaxed';
    nBindingLower = 0;
    nBindingUpper = 0;
else
    status = 'Normal';
    nBindingLower = sum(Pmin_eff > Pmin + 1e-9);
    nBindingUpper = sum(Pmax_eff < Pmax - 1e-9);
end

end
