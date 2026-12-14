function [X, d, info] = JD(A, X, nev, opts)
%JD Compute smallest eigenpairs with Jacobi–Davidson method.
%   [X,D,INFO] = JD(A,X0,NEV,OPTS) returns NEV smallest eigenpairs of the
%   real symmetric positive-definite matrix A. X0 is an initial N-by-NEX
%   trial basis and must satisfy NEX >= NEV. D contains the Ritz values.
%
%   OPTS is a struct with fields:
%                tol - Relative residual tolerance.
%            maxiter - Maximum number of iterations.
%     nex_max_factor - Factor to compute maximum search-space size.
%
%   INFO is a struct with fields:
%                   iter  - Number of iterations.
%              final_res  - Final relative eigenpair residual.
%               res_hist  - Relative residual at each iteration.
%             nlock_hist  - Number of locked eigenpairs per iteration.
%     projected_dim_hist  - Projected space dimension per iteration.
%                 reason  - "converged" or "maximum_iteration".
%            num_restart  - Number of search-space restarts.
%                t_<step> - Time spent in the computational phase <step>.

t_total_start = tic;

[N, nex] = size(X);

nex_max = opts.nex_max_factor * nex;
mytol = opts.tol;

% output information
info = struct();

info.iter = 0;
info.final_res = NaN;
info.res_hist = nan(opts.maxiter, 1);
info.nlock_hist = nan(opts.maxiter, 1);
info.projected_dim_hist = nan(opts.maxiter, 1);
info.reason = "maximum_iteration";
info.num_restart = 0;

info.t_total = 0;
info.t_normest = 0;
info.t_orth = 0;
info.t_rr = 0;
info.t_correction = 0;
info.t_gmres_orth = 0;
info.t_gmres_apply = 0;
info.t_gmres_solve = 0;
info.t_post_update = 0;
info.t_residual = 0;
info.t_lock = 0;
info.t_final_res = 0;
info.t_other = 0;

t_normest_start = tic;
normA = normest(A, 1e-3);
info.t_normest = toc(t_normest_start);

iter = 1;

% pre-step
t_orth_start = tic;
[X, ~] = qr(X, "econ");
info.t_orth = info.t_orth + toc(t_orth_start);

% RR
t_rr_start = tic;
info.projected_dim_hist(iter) = size(X, 2);
[Z, d] = tools.extraction.RR(A, X);
info.t_rr = info.t_rr + toc(t_rr_start);

% post-step
t_post_update_start = tic;
X = X * Z;
info.t_post_update = info.t_post_update + toc(t_post_update_start);

% check convergence
t_residual_start = tic;
[info.res_hist(iter), R, res_col] = ...
    tools.residuals.evp_residuals_diag(A, normA, X, d, nev, 0);
conv_flag = (info.res_hist(iter) <= mytol);
info.t_residual = info.t_residual + toc(t_residual_start);

% lock
t_lock_start = tic;
nlock = tools.locking.lock_diag(res_col, mytol);
info.nlock_hist(iter) = nlock;
info.t_lock = info.t_lock + toc(t_lock_start);

% loop
while iter < opts.maxiter && ~conv_flag
    iter = iter + 1;

    active_used = (nlock + 1) : nev;
    nw = length(active_used);

    % pre-step: correction
    t_correction_start = tic;
    U = X(:, 1 : nev);
    P = @(Y) Y - U * (U' * Y);
    W = -P(R(:, active_used));

    t_gmres_orth = zeros(nw, 1);
    t_gmres_apply = zeros(nw, 1);
    t_gmres_solve = zeros(nw, 1);
    parfor it_w = 1 : nw
        xnow = active_used(it_w);
        theta = d(xnow);
        Afun = @(Y) P(A * Y - Y * theta);
        [W(:, it_w), info_solver] = ...
            tools.linsolvers.myGMRES(Afun, W(:, it_w));

        t_gmres_orth(it_w) = info_solver.t_gmres_orth;
        t_gmres_apply(it_w) = info_solver.t_gmres_apply;
        t_gmres_solve(it_w) = info_solver.t_gmres_solve;
    end

    info.t_gmres_orth = info.t_gmres_orth + sum(t_gmres_orth);
    info.t_gmres_apply = info.t_gmres_apply + sum(t_gmres_apply);
    info.t_gmres_solve = info.t_gmres_solve + sum(t_gmres_solve);

    info.t_correction = info.t_correction + toc(t_correction_start);

    % pre-step: restart
    if size(X, 2) + nw > nex_max
        info.num_restart = info.num_restart + 1;
        X = X(:, 1 : nex);
    end

    % pre-step: orth
    t_orth_start = tic;
    W = W - X * (X' * W);
    [W, ~] = qr(W, "econ");
    W = W - X * (X' * W);
    [W, ~] = qr(W, "econ");
    X = [X, W];
    info.t_orth = info.t_orth + toc(t_orth_start);

    % RR
    t_rr_start = tic;
    info.projected_dim_hist(iter) = size(X, 2);
    [Z, d] = tools.extraction.RR(A, X);
    info.t_rr = info.t_rr + toc(t_rr_start);

    % post-step
    t_post_update_start = tic;
    X = X * Z;
    info.t_post_update = info.t_post_update + toc(t_post_update_start);

    % check convergence
    t_residual_start = tic;
    [info.res_hist(iter), R, res_col] = ...
        tools.residuals.evp_residuals_diag(A, normA, X, d, nev, 0);
    conv_flag = (info.res_hist(iter) <= mytol);
    info.t_residual = info.t_residual + toc(t_residual_start);

    % lock
    t_lock_start = tic;
    nlock = tools.locking.lock_diag(res_col, mytol);
    info.nlock_hist(iter) = nlock;
    info.t_lock = info.t_lock + toc(t_lock_start);
end

t_post_update_start = tic;
X = X(:, 1 : nev);
d = d(1 : nev);
info.t_post_update = info.t_post_update + toc(t_post_update_start);

info.iter = iter;
info.res_hist = info.res_hist(1 : iter);
info.nlock_hist = info.nlock_hist(1 : iter);
info.projected_dim_hist = info.projected_dim_hist(1 : iter);
if conv_flag
    info.reason = "converged";
end

t_final_res_start = tic;
[info.final_res] = ...
    tools.residuals.evp_residuals_diag(A, normA, X, d, nev, 0);
info.t_final_res = toc(t_final_res_start);

info.t_total = toc(t_total_start);

info.t_other = info.t_total - ( ...
    info.t_normest + ...
    info.t_orth + ...
    info.t_rr + ...
    info.t_correction + ...
    info.t_post_update + ...
    info.t_residual + ...
    info.t_lock + ...
    info.t_final_res);

end
