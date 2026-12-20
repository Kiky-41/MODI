function f = ed_field_name(methodName)
%ED_FIELD_NAME Sanitize a method name ("VAM-MODI") into a valid MATLAB
%struct field name ("VAM_MODI"). Used consistently everywhere a method
%name is used to key into a struct (results, options overrides, ...).
f = strrep(methodName, '-', '_');
end
