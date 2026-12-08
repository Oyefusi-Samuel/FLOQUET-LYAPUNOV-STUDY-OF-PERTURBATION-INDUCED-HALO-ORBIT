function s = tex_commas(n)
%TEX_COMMAS  Integer with thousands separators.
s = sprintf('%d', n); neg = s(1) == '-'; if neg, s = s(2:end); end
k = numel(s) - 3;
while k > 0, s = [s(1:k) ',' s(k+1:end)]; k = k - 3; end
if neg, s = ['-' s]; end
end
