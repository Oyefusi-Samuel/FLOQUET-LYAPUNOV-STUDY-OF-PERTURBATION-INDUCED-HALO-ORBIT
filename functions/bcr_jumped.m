function tf = bcr_jumped(o)
%BCR_JUMPED  True if a "converged" bicircular continuation ended on a
%   different orbit (perilune radius changed by more than a factor of 2
%   from the CR3BP orbit it started from), e.g. the 9:2 NRHO case that ends
%   with a perilune of ~1.1 million km. Such cases are reported as not
%   persisting along that branch, not as results.
if ~o.ok, tf = false; return; end
r = bcr_rp(o)/o.rp_cr3bp_km;
tf = r > 2 || r < 0.5;
end
