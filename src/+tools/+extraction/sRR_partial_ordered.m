function [Z, T]= sRR_partial_ordered(SX, SAX, n_select)

% SX must be orthonormal.

% Construct projected matrix Ap
Ap = SX' * SAX;

% Schur decomposition, ascending order eig
[Z, T] = tools.extraction.ordered_real_schur_selected(Ap, n_select);

end