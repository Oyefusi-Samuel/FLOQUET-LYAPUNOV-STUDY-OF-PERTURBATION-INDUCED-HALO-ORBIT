function tf = has_pert(P, name)
%HAS_PERT  True if perturbation NAME is active in model P.
tf = any(strcmp(P.model, name));
end
