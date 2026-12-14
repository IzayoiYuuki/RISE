function nlock = lock_diag(res, tol)
%LOCK_DIAG Count converged leading diagonal-mode residuals.

nlock = find([res(:) > tol / 100; true], 1) - 1;

end