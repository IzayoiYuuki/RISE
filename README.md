[![Version](https://img.shields.io/github/v/tag/IzayoiYuuki/RISE?label=version)](https://github.com/IzayoiYuuki/RISE/tags)
[![MATLAB](https://github.com/IzayoiYuuki/RISE/actions/workflows/run-tests.yml/badge.svg?branch=main)](https://github.com/IzayoiYuuki/RISE/actions/workflows/run-tests.yml)
[![GitHub](https://img.shields.io/github/license/izayoiyuuki/rise)](LICENSE.md)

# RISE – Randomized Iterative Symmetric Eigensolvers

The RISE Toolbox is a collection of randomized iterative eigensolvers to compute the smallest eigenpairs of a real symmetric positive definite matrix. The algorithms are developed in two manuscripts [[1](#ref1), [2](#ref2)].

## Dependencies

RISE requires MATLAB R2022a or later, as all seven eigensolvers use the economy-size QR factorization syntax `qr(A, 'econ')`, introduced in R2022a.

The Parallel Computing Toolbox (PCT) is an optional dependency that enables parallel solution of the correction equations in the classical (`JD`) and sketched decoupled (`sJD_blkdiag`) Jacobi–Davidson solvers. The code will still work if the PCT is not available, but these computations will be performed serially.

## Installation

To use the tooblox, it suffices to clone or download the repository and then add the `src` directory and its subdirectories to the MATLAB path. This can be achieved with:

```matlab
addpath(genpath("/path/to/Rise/Toolbox"));
savepath % Only necessary to save the change for future MATLAB sessions.
```

The following command installs RISE directly from the `.zip` archive:

```matlab
websave("rise.zip", "https://github.com/IzayoiYuuki/RISE/archive/refs/heads/master.zip");
unzip("rise.zip");
delete("rise.zip");
addpath(genpath(fullfile(pwd, "RISE-master", "src")));
savepath
```

## Tests

The toolbox includes a set of tests. The complete suite can be run with:

```matlab
run('test/test_all.m')
```

Each test uses a 64-by-64 matrix with known smallest eigenvalues 1 and 2. It
checks the stopping reason, the relative eigenpair residual (below
$10^{-10}$), and the maximum eigenvalue error (below $10^{-10}$).
All eigensolvers are summarized below.

## Usage

The following code computes the two smallest eigenpairs of A with direct Rayleigh--Ritz extraction with accuracy $10^{-12}$:

```matlab
n = size(A, 1);

X0 = randn(size(A, 1), 3);
opts = struct("tol", 1e-12, "maxiter", 200, "nex_max_factor", 4);
[X, d, info] = JD(A, X0, 2, opts);
```

Sketched solvers require a sketching function:

```matlab
Smat = randn(32, n) / sqrt(32);
S = @(X) Smat * X;

opts = struct("tol", 1e-12, "maxiter", 200, "alpha", 0.5);
[X, d, info] = sSI(A, S, X0, 2, opts);
```

Trace minimization accepts a linear-solver function handle:

```matlab
opts = struct("tol", 1e-12, "maxiter", 200);
[X, d, info] = TrMIN( ...
    A, X0, @tools.linsolvers.myGMRES, 2, opts);
```

The sketched Jacobi–Davidson solvers construct their sketch internally and require a sketch-size factor and an extraction method. The sketch dimension is `s = opts.s_factor * (nex_max + 2)`, where `nex_max = opts.nex_max_factor * size(X0, 2)`, and must satisfy `s <= size(A, 1)`.

```matlab
opts = struct("tol", 1e-12, "maxiter", 200, "nex_max_factor", 4,...
"alpha", 2,...       % Sketched tolerance is 2e-12.
"s_factor", 4,...    % Sketch dimension is 4 * (nex_max + 2).
"rr_method", "sRR"); % Alternatively, "sHRR".

[X, d, info] = sJD_coupled(A, X0, 2, opts);
```

The output `X` contains the computed Ritz vectors and `d` the corresponding Ritz values. The fields of `info` contain data about the convergence, residual, and timing. Use the help command to get documentation about the `opts` and `info` fields used by a specific eigensolver. More examples can be found in the test scripts below.

## Eigensolvers

RISE provides three classical and four sketched functions for computing the `nev` smallest eigenpairs of a real symmetric positive-definite matrix $A$. The classical methods use Rayleigh–Ritz (RR) extraction, while the sketched methods use either sketched Rayleigh–Ritz (sRR) or, where available, sketched harmonic Rayleigh–Ritz (sHRR) extraction based on a real Schur decomposition.

The table below summarises the interface of the seven eigensolvers. The initial subspace dimension is `nex = size(X0, 2)`, with `nex >= nev`. $X$ and $X_S$ are an orthonormal and a sketch-orthonormal search basis, respectively. Given a trial basis $Y$ and the thin QR factorization $SY=QG$, whitening gives $X_S=YG^{-1}$.

$X_a$ and $X_{S,a}$ denote the unlocked (active) basis columns. For Jacobi–Davidson, $U$ contains the wanted Ritz vectors, $U_S$ contains the wanted lifted, sketch-orthonormal Schur vectors (including complete real Schur blocks), and $U_{S,a}$ contains their unlocked columns. Let $T_a$ be the corresponding active principal submatrix of the real Schur factor, and $D_a$ its block-diagonal part.

| MATLAB interface | One iteration (after initial extraction) | Test file |
| --- | --- | --- |
| `SI(A,X0,nev,opts)` | Apply $A^{-1}$ to $X_a$ using a precomputed decomposition of $A$, orthonormalize against the locked columns, and apply RR to the updated basis. | [test_SI.m](test/SI/test_SI.m) |
| `sSI(A,S,X0,nev,opts)` | Apply $A^{-1}$ to $X_{S,a}$, sketch-orthonormalize against the locked columns, and apply sRR to the updated basis. | [test_sSI.m](test/SI/test_sSI.m) |
| `TrMIN(A,X0,LinSolver,nev,opts)` | With $P=I-XX^T$, approximately solve $PAP\Delta=PAX_a$, with $P\Delta=\Delta$. Update $X_a\gets X_a-\Delta$, orthonormalize against the locked columns, and apply RR. | [test_TrMIN.m](test/TrMIN/test_TrMIN.m) |
| `sTrMIN(A,S,X0,LinSolver,nev,opts)` | With $P_S=I-X_S(SX_S)^TS$, approximately solve $P_SAP_S\Delta=P_SAX_{S,a}$, with $P_S\Delta=\Delta$. Update $X_{S,a}\gets X_{S,a}-\Delta$, sketch-orthonormalize against the locked columns, and apply sRR. | [test_sTrMIN.m](test/TrMIN/test_sTrMIN.m) |
| `JD(A,X0,nev,opts)` | With $P_U=I-UU^T$, approximately solve $P_U(A-\theta_jI)w_j=-P_UAu_j$, with $P_Uw_j=w_j$, for each unlocked wanted Ritz pair $(\theta_j,u_j)$. Restart if necessary, orthonormalize the corrections against $X$, expand the search space, and apply RR. | [test_JD.m](test/JD/test_JD.m) |
| `sJD_coupled(A,X0,nev,opts)` | With $P_{S,U}=I-U_S(SU_S)^TS$, approximately solve $P_{S,U}AW-WT_a=-P_{S,U}AU_{S,a}$, with $P_{S,U}W=W$, by forward Schur-block substitution. Restart if necessary, sketch-orthonormalize the corrections against $X_S$, expand the search space, and apply sRR or sHRR. | [test_sJD_coupled.m](test/JD/test_sJD_coupled.m) |
| `sJD_blkdiag(A,X0,nev,opts)` | With the same projector $P_{S,U}$, approximately solve $P_{S,U}AW-WD_a=-P_{S,U}AU_{S,a}$, with $P_{S,U}W=W$, using independent Schur-block correction equations. Restart if necessary, sketch-orthonormalize the corrections against $X_S$, expand the search space, and apply sRR or sHRR. | [test_sJD_blkdiag.m](test/JD/test_sJD_blkdiag.m) |

### Implementation details

#### Search spaces and locking

SI and TrMIN maintain a search space of fixed size. All JD variants expand their search spaces and restart when the proposed expansion would exceed `nex_max = opts.nex_max_factor * nex`, retaining the leading `nex` Ritz/Schur vectors (extended if necessary to preserve a complete real Schur block in the sketched case). All methods use residual-based locking of leading converged vectors or Schur blocks.

#### Correction equations

TrMIN and sTrMIN accept a user-supplied `LinSolver`. The toolbox provides `@tools.linsolvers.myGMRES`, which uses five GMRES steps by default. JD uses this routine for its scalar correction equations. The sketched JD variants use GMRES for $1\times1$ Schur blocks and `tools.linsolvers.mySylvester_Krylov` (one-sided block Arnoldi) for $2\times2$ blocks, both with five Krylov steps. JD and sJD_blkdiag use `parfor` for independent corrections, whereas sJD_coupled accounts for the off-diagonal Schur couplings by sequential block substitution.

#### Sketching and extraction

sSI and sTrMIN take a user-supplied sketching function `S` and use sRR. The sketched JD variants construct an internal sparse-sign sketch with `s = opts.s_factor * (nex_max + 2)` rows, requiring `s <= size(A, 1)`. Their `opts.rr_method` selects `"sRR"` or `"sHRR"`, with partial ordering of the real Schur form by increasing real part of the eigenvalues. Complete $2\times2$ Schur blocks are preserved during extraction of the wanted subspace, locking and restarting.

#### Convergence check and final extraction

The classical methods stop at a relative eigenpair residual of at most `opts.tol`, whereas the sketched methods use a relative sketched Schur residual of at most `opts.alpha * opts.tol`. All four sketched methods finish with ordinary QR orthonormalization and classical (unsketched) RR extraction on the wanted subspace. All solvers return `nev` Ritz vectors in `X`, their Ritz values in ascending order in `d`, and the final unsketched relative eigenpair residual in `info.final_res`. For the sketched methods, `info.reason == "sketched_converged"` means that the iteration terminated because the sketched stopping criterion was achieved.

## References

<a name="ref1">[1]</a> Jingyu Liu and Yuqi Liu (2026). *Real-Arithmetic Sketched Eigensolvers for Symmetric Matrices*. arXiv preprint arXiv:2610.22261 [math.NA]. https://doi.org/10.48550/arXiv.2610.22261

<a name="ref2">[2]</a> Massimiliano Fasi, Stefan Güttel, Jingyu Liu, and Yuqi Liu (2026). *A Sketched Block Jacobi–Davidson Method for Large-Scale Symmetric Eigenvalue Problems*.