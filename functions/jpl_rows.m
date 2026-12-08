function D = jpl_rows(data)
%JPL_ROWS  Numeric matrix from the JPL periodic-orbit API 'data' field.
%   Entries can arrive as text ("-4.14E-01") or as numbers (the Jacobi
%   constant and stability index), so each entry is converted on its own.
num = @(v) conv1(v);
if iscell(data) && ~isempty(data) && iscell(data{1})
    D = cell2mat(cellfun(@(c) cellfun(num, c(:))', data, 'UniformOutput', false));
elseif iscell(data)
    D = cellfun(num, data);
else
    D = double(data);
end
end
function x = conv1(v)
if ischar(v) || isstring(v), x = str2double(v); else, x = double(v); end
end
