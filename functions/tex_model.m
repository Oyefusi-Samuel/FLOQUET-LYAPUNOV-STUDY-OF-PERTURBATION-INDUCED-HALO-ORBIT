function s = tex_model(extra)
%TEX_MODEL  Label of a bicircular case.
if isempty(extra), s = 'BCR4BP'; else, s = 'BCR4BP+SRP'; end
end
