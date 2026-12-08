function s = tex_pct(x)
%TEX_PCT  Relative change as a percentage (or a power of ten if tiny).
if isnan(x), s = 'n.c.'; return; end
if abs(x) >= 1e-3
    s = sprintf('%+.2f\\%%', 100*x);
else
    e = floor(log10(abs(x))); m = x/10^e;
    s = sprintf('$%+.1f\\times10^{%d}$', m, e);
end
end
