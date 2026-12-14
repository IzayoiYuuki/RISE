function [X, info] = mySylvester_Krylov(A, B, rhs, m)
%MYSYLVESTER_KRYLOV Solve A*X-X*B=rhs with one-sided block Arnoldi.
% A*X - X*B = rhs, using one-sided block Arnoldi.
% Assume no Arnoldi breakdown; keep B unchanged in the projected equation.
% Omit m for five unrolled steps; supply m for the loop-based version.

info.t_gmres_orth = 0;
info.t_gmres_apply = 0;
info.t_gmres_solve = 0;

[N, nrhs] = size(rhs);

if ~isa(A, 'function_handle')
    A = @(Y) A * Y;
end

if nargin < 4
    % Repeated MATLAB array indexing is costly, so the five steps are unrolled for speed.
    % Hessenberg coefficients
    H = zeros(5 * nrhs);
    i1 = 1 : nrhs;
    i2 = nrhs + i1;
    i3 = 2 * nrhs + i1;
    i4 = 3 * nrhs + i1;
    i5 = 4 * nrhs + i1;

    %--------------------------------------------------------------
    % V1
    %--------------------------------------------------------------
    t_gmres_orth_start = tic;
    [V1, Gamma] = qr(rhs, "econ");
    info.t_gmres_orth = toc(t_gmres_orth_start);

    %==============================================================
    % Step 1
    %==============================================================
    t_gmres_apply_start = tic;
    W = A(V1);
    info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

    t_gmres_orth_start = tic;
    h = V1' * W;
    H(i1, i1) = h;
    W = W - V1 * h;

    [V2, H(i2, i1)] = qr(W, "econ");
    info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);

    %==============================================================
    % Step 2
    %==============================================================
    t_gmres_apply_start = tic;
    W = A(V2);
    info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

    t_gmres_orth_start = tic;
    h = V1' * W;
    H(i1, i2) = h;
    W = W - V1 * h;

    h = V2' * W;
    H(i2, i2) = h;
    W = W - V2 * h;

    [V3, H(i3, i2)] = qr(W, "econ");
    info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);

    %==============================================================
    % Step 3
    %==============================================================
    t_gmres_apply_start = tic;
    W = A(V3);
    info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

    t_gmres_orth_start = tic;
    h = V1' * W;
    H(i1, i3) = h;
    W = W - V1 * h;

    h = V2' * W;
    H(i2, i3) = h;
    W = W - V2 * h;

    h = V3' * W;
    H(i3, i3) = h;
    W = W - V3 * h;

    [V4, H(i4, i3)] = qr(W, "econ");
    info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);

    %==============================================================
    % Step 4
    %==============================================================
    t_gmres_apply_start = tic;
    W = A(V4);
    info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

    t_gmres_orth_start = tic;
    h = V1' * W;
    H(i1, i4) = h;
    W = W - V1 * h;

    h = V2' * W;
    H(i2, i4) = h;
    W = W - V2 * h;

    h = V3' * W;
    H(i3, i4) = h;
    W = W - V3 * h;

    h = V4' * W;
    H(i4, i4) = h;
    W = W - V4 * h;

    [V5, H(i5, i4)] = qr(W, "econ");
    info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);

    %==============================================================
    % Step 5
    %==============================================================
    t_gmres_apply_start = tic;
    W = A(V5);
    info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

    t_gmres_orth_start = tic;
    h = V1' * W;
    H(i1, i5) = h;
    W = W - V1 * h;

    h = V2' * W;
    H(i2, i5) = h;
    W = W - V2 * h;

    h = V3' * W;
    H(i3, i5) = h;
    W = W - V3 * h;

    h = V4' * W;
    H(i4, i5) = h;
    W = W - V4 * h;

    h = V5' * W;
    H(i5, i5) = h;
    info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);

    %==============================================================
    % Projected Sylvester equation
    %==============================================================
    t_gmres_solve_start = tic;
    V = [V1, V2, V3, V4, V5];
    % X = V*Y, with V'*(A*X - X*B - rhs) = 0.
    rhs_proj = zeros(5 * nrhs, nrhs);
    rhs_proj(i1, :) = Gamma;
    Y = sylvester(H, -B, rhs_proj);
    X = V * Y;
    info.t_gmres_solve = toc(t_gmres_solve_start);
else
    % Arnoldi basis and Hessenberg matrix
    V = zeros(N, nrhs, m);
    H = zeros(m * nrhs);
    i1 = 1 : nrhs;

    t_gmres_orth_start = tic;
    [V(:, :, 1), Gamma] = qr(rhs, "econ");
    info.t_gmres_orth = toc(t_gmres_orth_start);

    for j = 1 : m
        cols = (j - 1) * nrhs + i1;

        t_gmres_apply_start = tic;
        W = A(V(:, :, j));
        info.t_gmres_apply = info.t_gmres_apply + toc(t_gmres_apply_start);

        t_gmres_orth_start = tic;
        for i = 1 : j
            rows = (i - 1) * nrhs + i1;
            h = V(:, :, i)' * W;
            H(rows, cols) = h;
            % Match the fixed version: omit the unused final residual update.
            if j < m || i < j
                W = W - V(:, :, i) * h;
            end
        end

        if j < m
            next = j * nrhs + i1;
            [V(:, :, j + 1), H(next, cols)] = qr(W, "econ");
        end
        info.t_gmres_orth = info.t_gmres_orth + toc(t_gmres_orth_start);
    end

    % Projected Sylvester equation
    t_gmres_solve_start = tic;
    V = reshape(V, N, m * nrhs);
    % X = V*Y, with V'*(A*X - X*B - rhs) = 0.
    rhs_proj = zeros(m * nrhs, nrhs);
    rhs_proj(i1, :) = Gamma;
    Y = sylvester(H, -B, rhs_proj);
    X = V * Y;
    info.t_gmres_solve = toc(t_gmres_solve_start);
end

end
