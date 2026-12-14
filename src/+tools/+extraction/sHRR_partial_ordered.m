function [Z, T]= sHRR_partial_ordered(SX, SAX, n_select)
%SHRR_PARTIAL_ORDERED Extract partially ordered sketched harmonic Ritz pairs.

% SX must be orthonormal.

% Construct projected matrix Ap
[U, R] = qr(SAX, 'econ');
Ap = (U' * SX) \ R;

% Schur decomposition, ascending order eig
[Z, T] = tools.extraction.ordered_real_schur_selected(Ap, n_select);

end