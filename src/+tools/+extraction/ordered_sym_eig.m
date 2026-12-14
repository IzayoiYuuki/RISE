function [V, d] = ordered_sym_eig(A)
%ORDERED_SYM_EIG Compute eigenpairs ordered by ascending eigenvalue.

[V, D] = eig(A);

d = diag(D);

[~, idx] = sort(d, 'ascend');

V = V(:, idx);
d = d(idx);

end