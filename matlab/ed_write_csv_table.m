function ed_write_csv_table(filepath, headers, rows)
%ED_WRITE_CSV_TABLE Write a simple headers+rows table to a CSV file using
%only base fopen/fprintf (works identically in MATLAB and Octave, no
%writetable/Statistics-Toolbox dependency, no toolbox-specific Excel
%writer required). rows is a cell array (nRows x nCols); each cell is
%either a scalar numeric value, a logical, or a string/char.

fid = fopen(filepath, 'w');
if fid < 0
    error('ed_write_csv_table:openFailed', 'Could not open %s for writing.', filepath);
end

fprintf(fid, '%s\n', strjoin(cellfun(@ed_csv_escape, headers, 'UniformOutput', false), ','));

for r = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for c = 1:size(rows, 2)
        parts{c} = ed_csv_escape(rows{r, c});
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end

fclose(fid);

end
