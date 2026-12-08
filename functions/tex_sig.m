function s = tex_sig(v, n)
%TEX_SIG  n significant digits, LaTeX powers of ten.
s = sprintf(['%.' num2str(n) 'g'], v);
k = strfind(s, 'e');
if ~isempty(k)
    p = sscanf(s(k+1:end), '%d');
    s = ['$' s(1:k-1) '\times10^{' num2str(p) '}$'];
end
end
