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

Smat = randn(32, n) / sqrt(32);
S = @(Y) Smat * Y;
[X, d, info] = sTrMIN(A, S, X0, @tools.linsolvers.myGMRES, nev, opts);

residual = norm(A * X - X * diag(d), 'fro') / ...
    (norm(A, 2) + max(abs(d))) / norm(X, 'fro');
eigenvalue_error = norm(sort(d) - (1:nev)', inf);

assert(info.reason == "sketched_converged", 'sTrMIN did not converge.');
assert(residual < 1e-10, 'sTrMIN: eigenpair residual is too large.');
assert(eigenvalue_error < 1e-10, 'sTrMIN: eigenvalues are inaccurate.');

fprintf('sTrMIN: passed, %d iterations, residual %.3e, eigenvalue error %.3e.\n', ...
    info.iter, residual, eigenvalue_error);
