function D = jpl_rows(data)
%JPL_ROWS  Numeric matrix from the JPL periodic-orbit API 'data' field.
% JPL returns an array of arrays of strings; jsondecode may give a cell of
% cells or a cell matrix depending on the MATLAB version.
if iscell(data) && ~isempty(data) && iscell(data{1})
    D = cell2mat(cellfun(@(c) str2double(c(:))', data, 'UniformOutput', false));
elseif iscell(data)
    D = str2double(data);
else
    D = double(data);
end
end
