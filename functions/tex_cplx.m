function s = tex_cplx(z)
%TEX_CPLX  Real multiplier, or a complex pair written once as a +- bi.
if abs(imag(z)) < 1e-12*max(1, abs(z))
    s = tex_sig(real(z), 9);
else
    s = sprintf('$%s\\pm%si$', strrep(tex_sig(real(z),6),'$',''), strrep(tex_sig(abs(imag(z)),6),'$',''));
end
end
