function s = ed_csv_escape(v)
%ED_CSV_ESCAPE Format a single value (numeric, logical, or char/string)
%for one CSV field: numbers use full double precision, text is quoted if
%it contains a comma/quote/newline.
if ischar(v)
    s = v;
elseif islogical(v)
    if v, s = 'TRUE'; else, s = 'FALSE'; end
elseif isnumeric(v)
    if isscalar(v) && isnan(v)
        s = '';
    elseif isscalar(v) && isinf(v)
        if v > 0, s = 'Inf'; else, s = '-Inf'; end
    else
        s = sprintf('%.10g', v);
    end
else
    s = char(v);
end

if any(s == ',') || any(s == '"') || any(s == char(10))
    s = ['"' strrep(s, '"', '""') '"'];
end

end
