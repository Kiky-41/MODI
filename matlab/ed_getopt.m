function val = ed_getopt(opts, name, default)
%ED_GETOPT Return opts.(name) if present, otherwise DEFAULT. Lets every
%method work with sensible defaults while still being fully configurable
%from the experiment driver via a single opts struct.
if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = default;
end
end
