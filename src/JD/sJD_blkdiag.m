function [X, d, info] = sJD_blkdiag(A, X, nev, opts)
%SJD_BLKDIAG Compute smallest eigenpairs with sketched Jacobi–Davidson method.
%   [X,D,INFO] = SJD_BLKDIAG(A,X0,NEV,OPTS) uses independent scalar or
%   two-by-two Schur block correction equations. A is real, symmetric, and
%   positive definite. X0 is an initial N-by-NEX trial basis with NEX >= NEV.
%
%   OPTS is a struct with fields:
%                tol - Relative residual tolerance.
%            maxiter - Maximum number of iterations.
%              alpha - Sketched residual tolerance relative to opts.tol.
%           s_factor - Sketch dimension relative to maximum search-space size.
%     nex_max_factor - Factor to compute maximum search-space size.
%          rr_method - Extraction method, "sRR" or "sHRR".
%
%   INFO is a struct with fields:
%                   iter - Number of iterations.
%              final_res - Final relative eigenpair residual.
%               res_hist - Relative residual at each iteration.
%             nlock_hist - Number of locked eigenpairs per iteration.
%     projected_dim_hist - Projected space dimension per iteration.
%                 reason - "sketched_converged" or "maximum_iteration".
%            num_restart - Number of search-space restarts.
%               t_<step> - Time spent in the computational phase <step>.

t_total_start = tic;

[N, nex] = size(X);

s = opts.s_factor * (opts.nex_max_factor * nex + 2);
nex_max = opts.nex_max_factor * nex;
mytol = opts.tol * opts.alpha;
switch opts.rr_method
    case "sRR"
        my_rr = @tools.extraction.sRR_partial_ordered;
    case "sHRR"
        my_rr = @tools.extraction.sHRR_partial_ordered;
end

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

S_mat = tools.sparse_sign(s, N);
S = @(Y) S_mat * Y;

iter = 1;

% pre-step
t_orth_start = tic;
SX = S(X);
[SX, G_X] = qr(SX, "econ");
SAX = S(A * X) / G_X;
info.t_orth = info.t_orth + toc(t_orth_start);

% sRR
t_rr_start = tic;
info.projected_dim_hist(iter) = size(SX, 2);
[Z, T] = my_rr(SX, SAX, nex);
mynev = tools.schur_block_end(T, nev);
info.t_rr = info.t_rr + toc(t_rr_start);

% post-step
t_post_update_start = tic;
X = X * (G_X \ Z);
SX = SX * Z;
SAX = SAX * Z;
info.t_post_update = info.t_post_update + toc(t_post_update_start);

% check convergence
t_residual_start = tic;
[info.res_hist(iter), ~, res_col] = ...
    tools.residuals.evp_sresiduals_schur( ...
    normA, SX, SAX, T, mynev, 0);
conv_flag = (info.res_hist(iter) <= mytol);
info.t_residual = info.t_residual + toc(t_residual_start);

% lock
t_lock_start = tic;
nlock = tools.locking.lock_schur(T, res_col, mytol);
info.nlock_hist(iter) = nlock;
info.t_lock = info.t_lock + toc(t_lock_start);

% loop
while iter < opts.maxiter && ~conv_flag
    iter = iter + 1;

    active_used = (nlock + 1) : mynev;
    nw = length(active_used);

    % pre-step: correction
    t_correction_start = tic;
    U = X(:, 1 : mynev);
    SU = SX(:, 1 : mynev);
    P = @(Y) Y - U * (SU' * S(Y));
    W = -P(A * U(:, active_used));

    block_starts = zeros(nw, 1);
    block_ends = zeros(nw, 1);
    block_shifts = cell(nw, 1);
    nblock = 0;
    first = nlock + 1;

    while first <= mynev
        last = tools.schur_block_end(T, first);
        idx = first : last;

        nblock = nblock + 1;

        % Local column indices in W.
        block_starts(nblock) = first - nlock;
        block_ends(nblock) = last - nlock;
        block_shifts{nblock} = T(idx, idx);

        first = last + 1;
    end

    block_solutions = cell(nblock, 1);
    t_gmres_orth = zeros(nblock, 1);
    t_gmres_apply = zeros(nblock, 1);
    t_gmres_solve = zeros(nblock, 1);

    parfor iblock = 1 : nblock
        idx = block_starts(iblock) : block_ends(iblock);
        rhs = W(:, idx);
        T_block = block_shifts{iblock};

        if size(T_block, 1) == 1
            Afun = @(Y) P(A * Y - Y * T_block);
            [W_block, info_solver] = ...
                tools.linsolvers.myGMRES(Afun, rhs);
        else
            Afun = @(Y) P(A * Y);
            [W_block, info_solver] = ...
                tools.linsolvers.mySylvester_Krylov(Afun, T_block, rhs);
        end

        block_solutions{iblock} = W_block;
        t_gmres_orth(iblock) = info_solver.t_gmres_orth;
        t_gmres_apply(iblock) = info_solver.t_gmres_apply;
        t_gmres_solve(iblock) = info_solver.t_gmres_solve;
    end

    for iblock = 1 : nblock
        idx = block_starts(iblock) : block_ends(iblock);
        W(:, idx) = block_solutions{iblock};
    end

    info.t_gmres_orth = info.t_gmres_orth + sum(t_gmres_orth);
    info.t_gmres_apply = info.t_gmres_apply + sum(t_gmres_apply);
    info.t_gmres_solve = info.t_gmres_solve + sum(t_gmres_solve);
    info.t_correction = info.t_correction + toc(t_correction_start);

    % pre-step: restart
    if size(X, 2) + nw > nex_max
        info.num_restart = info.num_restart + 1;

        mynex = tools.schur_block_end(T, nex);
        X = X(:, 1 : mynex);
        SX = SX(:, 1 : mynex);
        SAX = SAX(:, 1 : mynex);
    end

    % pre-step: orth
    t_orth_start = tic;
    mynex = size(X, 2);
    SW = S(W);

    G_X_W = SX' * SW;
    SW = SW - SX * G_X_W;
    [SW, G_W] = qr(SW, "econ");
    tmp = SX' * SW;
    SW = SW - SX * tmp;
    G_X_W = G_X_W + tmp * G_W;
    [SW, tmp] = qr(SW, "econ");
    G_W = tmp * G_W;

    SAW = (S(A * W) - SAX * G_X_W) / G_W;

    SX = [SX, SW];
    SAX = [SAX, SAW];
    info.t_orth = info.t_orth + toc(t_orth_start);

    % sRR
    t_rr_start = tic;
    info.projected_dim_hist(iter) = size(SX, 2);
    [Z, T] = my_rr(SX, SAX, nex);
    mynev = tools.schur_block_end(T, nev);
    info.t_rr = info.t_rr + toc(t_rr_start);

    % post-step
    t_post_update_start = tic;
    C_W = G_W \ Z((mynex + 1) : end, :);
    C_X = Z(1 : mynex, :) - G_X_W * C_W;
    X = X * C_X + W * C_W;
    SX = SX * Z;
    SAX = SAX * Z;
    info.t_post_update = info.t_post_update + toc(t_post_update_start);

    % check convergence
    t_residual_start = tic;
    [info.res_hist(iter), ~, res_col] = ...
        tools.residuals.evp_sresiduals_schur( ...
        normA, SX, SAX, T, mynev, 0);
    conv_flag = (info.res_hist(iter) <= mytol);
    info.t_residual = info.t_residual + toc(t_residual_start);

    % lock
    t_lock_start = tic;
    nlock = tools.locking.lock_schur(T, res_col, mytol);
    info.nlock_hist(iter) = nlock;
    info.t_lock = info.t_lock + toc(t_lock_start);
end

t_post_update_start = tic;
X = X(:, 1 : mynev);
info.t_post_update = info.t_post_update + toc(t_post_update_start);

% pre-step
t_orth_start = tic;
[X, ~] = qr(X, "econ");
info.t_orth = info.t_orth + toc(t_orth_start);

% RR
t_rr_start = tic;
[Z, d] = tools.extraction.RR(A, X);
info.t_rr = info.t_rr + toc(t_rr_start);

% post-step
t_post_update_start = tic;
X = X * Z(:, 1 : nev);
d = d(1 : nev);
info.t_post_update = info.t_post_update + toc(t_post_update_start);

info.iter = iter;
info.res_hist = info.res_hist(1 : iter);
info.nlock_hist = info.nlock_hist(1 : iter);
info.projected_dim_hist = info.projected_dim_hist(1 : iter);

if conv_flag
    info.reason = "sketched_converged";
end

t_final_res_start = tic;
info.final_res = ...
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
