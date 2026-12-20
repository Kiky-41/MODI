function T = ed_stat_descriptive(dataStruct, methodOrder)
%ED_STAT_DESCRIPTIVE Descriptive statistics (n, mean, std, min, Q1, median,
%Q3, max, skewness, excess kurtosis, coefficient of variation) for every
%method in dataStruct (a struct of equal- or unequal-length numeric
%vectors, keyed by ed_field_name(method)). Implemented from raw moment
%formulas only (no Statistics Toolbox skewness()/kurtosis() functions).
%
%   T is a struct array, one element per method, in methodOrder.

T = struct('method', {}, 'n', {}, 'mean', {}, 'std', {}, 'min', {}, ...
    'q1', {}, 'median', {}, 'q3', {}, 'max', {}, 'skewness', {}, ...
    'kurtosis', {}, 'cv', {});

for i = 1:numel(methodOrder)
    name = methodOrder{i};
    x = dataStruct.(ed_field_name(name));
    x = x(:);
    n = numel(x);
    mu = mean(x);
    sdv = std(x); % sample std (N-1), MATLAB/Octave default

    m2 = mean((x - mu).^2);
    m3 = mean((x - mu).^3);
    m4 = mean((x - mu).^4);
    if m2 > 0
        skew = m3 / m2^1.5;
        kurt = m4 / m2^2 - 3; % excess kurtosis
    else
        skew = 0;
        kurt = 0;
    end

    xs = sort(x);
    q1 = ed_percentile(xs, 25);
    med = ed_percentile(xs, 50);
    q3 = ed_percentile(xs, 75);

    row.method = name;
    row.n = n;
    row.mean = mu;
    row.std = sdv;
    row.min = min(x);
    row.q1 = q1;
    row.median = med;
    row.q3 = q3;
    row.max = max(x);
    row.skewness = skew;
    row.kurtosis = kurt;
    if mu ~= 0
        row.cv = sdv / abs(mu);
    else
        row.cv = NaN;
    end

    T(end+1) = row; %#ok<AGROW>
end

end
