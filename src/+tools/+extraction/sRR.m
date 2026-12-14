function [Z, T]= sRR(SX, SAX)
%SRR Extract sketched Ritz pairs.

% SX must be orthonormal.

% Construct projected matrix Ap
Ap = SX' * SAX;

% Schur decomposition, ascending order eig
[Z, T] = tools.extraction.ordered_real_schur(Ap);

end