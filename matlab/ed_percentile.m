function v = ed_percentile(sortedX, p)
%ED_PERCENTILE Linear-interpolation percentile (numpy/Excel "PERCENTILE.INC"
%convention) of an already-sorted vector sortedX, for percentile p in
%[0,100]. No Statistics Toolbox prctile() dependency.
n = numel(sortedX);
if n == 1
    v = sortedX(1);
    return;
end
rank = 1 + (p/100) * (n - 1);
lo = floor(rank);
hi = ceil(rank);
lo = min(max(lo,1), n);
hi = min(max(hi,1), n);
frac = rank - lo;
v = sortedX(lo) + frac * (sortedX(hi) - sortedX(lo));
end
