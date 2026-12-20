function SW = ed_stat_shapiro_table(dataStruct, methodOrder, alpha)
%ED_STAT_SHAPIRO_TABLE Run ed_stat_shapiro_wilk for every method and
%return a struct array (method, n, W, pValue, isNormal_at_alpha).
if nargin < 3, alpha = 0.05; end

SW = struct('method', {}, 'n', {}, 'W', {}, 'pValue', {}, 'isNormal', {});

for i = 1:numel(methodOrder)
    x = dataStruct.(ed_field_name(methodOrder{i}));
    x = x(:);
    [W, p] = ed_stat_shapiro_wilk(x);

    row.method = methodOrder{i};
    row.n = numel(x);
    row.W = W;
    row.pValue = p;
    row.isNormal = p > alpha;

    SW(end+1) = row; %#ok<AGROW>
end

end
