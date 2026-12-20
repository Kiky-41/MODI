function [headers, rows] = ed_structarray_to_rows(S)
%ED_STRUCTARRAY_TO_ROWS Convert a struct array (or a 1x1 struct with
%vector-valued fields, or a plain scalar struct) into a headers+rows cell
%table suitable for ed_write_csv_table.
if isempty(S)
    headers = {};
    rows = {};
    return;
end

headers = fieldnames(S);

if numel(S) == 1 && any(structfun(@(f) numel(f) > 1 && ~ischar(f), S))
    % Scalar struct whose fields are vectors (e.g. groupMeans, groupN) --
    % expand into one row per vector element instead.
    n = max(structfun(@(f) numel(f) * (~ischar(f)), S));
    rows = cell(n, numel(headers));
    for c = 1:numel(headers)
        val = S.(headers{c});
        for r = 1:n
            if ischar(val)
                rows{r, c} = val;
            elseif numel(val) >= r
                rows{r, c} = val(r);
            else
                rows{r, c} = '';
            end
        end
    end
else
    rows = cell(numel(S), numel(headers));
    for r = 1:numel(S)
        for c = 1:numel(headers)
            rows{r, c} = S(r).(headers{c});
        end
    end
end

end
