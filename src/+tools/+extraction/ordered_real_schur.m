function [U, T] = ordered_real_schur(A)
%ORDERED_REAL_SCHUR Compute a real Schur form ordered by eigenvalue.

[U, T] = schur(A, 'real');

lambda = ordeig(T);

[~, ~, cluster] = unique(real(lambda), "sorted");

cluster = max(cluster) + 1 - cluster;

[U, T] = ordschur(U, T, cluster);

end