clear;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));

% Small SPD matrix with known smallest eigenvalues 1 and 2.
n = 64;
A = diag([1, 2, linspace(6, 30, n - 2)]);
X0 = randn(n, 3);
nev = 2;

opts.tol = 1e-12;
opts.maxiter = 200;
opts.alpha = 0.5;
opts.nex_max_factor = 4;
opts.s_factor = 4;
opts.rr_method = "sRR";

[X, d, info] = sJD_blkdiag(A, X0, nev, opts);

residual = norm(A * X - X * diag(d), 'fro') / ...
    (norm(A, 2) + max(abs(d))) / norm(X, 'fro');
eigenvalue_error = norm(sort(d) - (1:nev)', inf);

assert(info.reason == "sketched_converged", 'sJD_blkdiag did not converge.');
assert(residual < 1e-10, 'sJD_blkdiag: eigenpair residual is too large.');
assert(eigenvalue_error < 1e-10, 'sJD_blkdiag: eigenvalues are inaccurate.');

fprintf('sJD_blkdiag: passed, %d iterations, residual %.3e, eigenvalue error %.3e.\n', ...
    info.iter, residual, eigenvalue_error);
