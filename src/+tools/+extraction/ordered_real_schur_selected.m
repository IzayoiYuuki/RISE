function [U, T] = ordered_real_schur_selected(A, n_select)
%ORDERED_REAL_SCHUR_SELECTED Partially order a real Schur decomposition.

[U, T] = schur(A, 'real');

lambda = ordeig(T);

[~, ~, cluster] = unique(real(lambda), "sorted");

sorted_cluster = sort(cluster);
cutoff_cluster = sorted_cluster(n_select);

cluster = max(cutoff_cluster + 2 - cluster, 1);

[U, T] = ordschur(U, T, cluster);

end