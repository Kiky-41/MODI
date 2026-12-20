function R = ed_method_vam_modi(unit_data, load_demand, opts, commitMask)
%ED_METHOD_VAM_MODI Economic Dispatch via Transportation reformulation:
%Vogel's Approximation Method (VAM) for the initial basic feasible
%solution, optimized with MODI. Combination of the original
%ED_VAM_MODI.m, refactored onto the shared ed_run_horizon driver so it is
%directly comparable with the other five methods.
%
%   Work-unit counting: local_solve_hour returns a 3rd output, nPivots,
%   the number of MODI pivots performed this hour (numel(objHist)-1, i.e.
%   how many times ed_modi_optimize.m's while-loop actually stepped the
%   basis, excluding the initial BFS entry in objHist). Passed through
%   ed_run_horizon.m into R.total_func_evals (the field name is shared
%   with the metaheuristics' fitness-evaluation count purely so both
%   families expose ONE work-unit total per method; the two counts are NOT
%   directly comparable -- a MODI pivot and a fitness evaluation are
%   different units of work -- but each is the natural "how much work did
%   this method do" measure within its own algorithm family, added in
%   response to a reviewer request for evaluation/work-budget fairness
%   auditing across all seven methods.
if nargin < 3, opts = struct(); end
if nargin < 4, commitMask = []; end

genBlockMW_default = ed_getopt(opts, 'genBlockMW_default', 10.0);
genBlockMW_fine     = ed_getopt(opts, 'genBlockMW_fine', 5.0);
demandBlockMW       = ed_getopt(opts, 'demandBlockMW', 50.0);
modiTol             = ed_getopt(opts, 'modiTol', 1e-6);
maxModiIter         = ed_getopt(opts, 'maxModiIter', 20000);
EPS_BFS             = ed_getopt(opts, 'EPS_BFS', 1e-10);
perturbScale        = ed_getopt(opts, 'perturbScale', 1e-4);
stallLimit          = ed_getopt(opts, 'stallLimit', 150);
objRelTol           = ed_getopt(opts, 'objRelTol', 1e-7);

R = ed_run_horizon('VAM-MODI', unit_data, load_demand, opts, ...
    @(a,b,c,Pmin_eff,Pmax_eff,Pd,opts_,t) local_solve_hour( ...
        a,b,c,Pmin_eff,Pmax_eff,Pd, ...
        genBlockMW_default, genBlockMW_fine, demandBlockMW, ...
        modiTol, maxModiIter, EPS_BFS, perturbScale, stallLimit, objRelTol), commitMask);

end

function [P_opt, objHist, nPivots] = local_solve_hour(a, b, c, Pmin_eff, Pmax_eff, Pd, ...
    genBlockMW_default, genBlockMW_fine, demandBlockMW, ...
    modiTol, maxModiIter, EPS_BFS, perturbScale, stallLimit, objRelTol)

NG = length(a);
Pd_inc = Pd - sum(Pmin_eff);

T = ed_build_transport_vam(a, b, c, Pmin_eff, Pmax_eff, Pd_inc, ...
    genBlockMW_default, genBlockMW_fine, demandBlockMW, perturbScale);

[X0, basis0] = ed_vam_initial_bfs(T.cost, T.supply, T.demand);

% dummyMask marks the slack column that absorbs unused supply capacity
% (see ed_assemble_transport.m); it is priced at an artificial sentinel
% cost that would otherwise dominate the raw MODI objective by 1-2 orders
% of magnitude and make objHist meaningless as a real-IDR cost trace (see
% ed_modi_optimize.m's dummyMask doc-comment). realObjHist excludes it;
% adding the fixed cost of every generator sitting at Pmin_eff turns that
% into a genuine, comparable-in-IDR "best-so-far Hour-1 cost per pivot"
% history -- used by convergence_boxplot_scripts/generate_convergence_boxplot.m
% for the 7-method convergence curve. Xopt/P_opt themselves are completely
% unaffected by this -- only the returned history changes.
dummyMask = repmat(T.isDummyCol(:)', size(T.cost, 1), 1);
baselineCost = sum(a + b .* Pmin_eff + c .* Pmin_eff.^2);

[Xopt, ~, ~, realObjHist] = ed_modi_optimize(T.cost, X0, basis0, ...
    modiTol, maxModiIter, EPS_BFS, stallLimit, objRelTol, dummyMask);

objHist = realObjHist + baselineCost;
nPivots = max(0, numel(objHist) - 1);

P_opt = ed_recover_dispatch(Xopt, T, Pmin_eff, NG);

end
