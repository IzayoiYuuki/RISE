# RandomizedEigensolverToolbox

Randomized eigensolvers for the smallest eigenpairs of a real symmetric positive definite matrix.
Algorithms bases on:
1. Jingyu Liu and Yuqi Liu. *Real-Arithmetic Sketched Eigensolvers for Symmetric Matrices*. 
2. Massimiliano Fasi, Stefan Güttel, Jingyu Liu, and Yuqi Liu. *A Sketched Block Jacobi–Davidson Method for Large-Scale Symmetric Eigenvalue Problems*.

## Tests

From the toolbox root, run either command in a fresh MATLAB workspace.

```matlab
run('test/test_all.m')            % For all solvers
run('test/JD/test_sJD_coupled.m') % For one specified solver
```

Each test uses a 64-by-64 matrix with known smallest eigenvalues 1 and 2.
It checks the stopping reason, the relative eigenpair residual (below $10^{-10}$), and the maximum eigenvalue error (below $10^{-10}$).
All eigensolvers are summarized below.

## Eigensolvers

Write $X_S$ for a sketch-orthonormal basis, so $(SX_S)^T(SX_S)=I$. Given a trial basis $Y$ and the thin QR factorization $SY=QG$, whitening gives $X_S=YG^{-1}$.

| MATLAB call | One iteration | Test file |
|---|---|---|
| `SI(A,X0,nev,opts)` | Update $X \leftarrow A^{-1}X$, orthonormalize $X$, and apply RR on $X$. | [test_SI.m](test/SI/test_SI.m) |
| `sSI(A,S,X0,nev,opts)` | Form $X_S=A^{-1}X_S$, whiten (sketched orthogonalize) $X_S$, and apply sRR on $X_S$. | [test_sSI.m](test/SI/test_sSI.m) |
| `TrMIN(A,X0,LinSolver,nev,opts)` | With $P=I-XX^T$, approximately solve $PAP\Delta=PAX$ subject to $P\Delta=\Delta$. Update $X\gets X-\Delta$, orthonormalize $X$, and apply RR on $X$. | [test_TrMIN.m](test/TrMIN/test_TrMIN.m) |
| `sTrMIN(A,S,X0,LinSolver,nev,opts)` | With $P_S=I-X_S(SX_S)^TS$, approximately solve $P_SAP_S\Delta=P_SAX_S$ subject to $P_S\Delta=\Delta$. Update $X_S\gets X_S-\Delta$, whiten $X_S$, and apply sRR on $X_S$. | [test_sTrMIN.m](test/TrMIN/test_sTrMIN.m) |
| `JD(A,X0,nev,opts)` | For each selected Ritz pair $(\theta_j,u_j)$, approximately solve $P(A-\theta_j I)w_j=-PAu_j$ subject to $Pw_j=w_j$. Orthonormalize the corrections $W$ against $X$, update $X\gets[X,W]$, and apply RR on $X$. | [test_JD.m](test/JD/test_JD.m) |
| `sJD_coupled(A,X0,nev,opts)` | Approximately solve $P_SAW-WT=-P_SAU_S$ subject to $P_SW=W$ by forward block substitution. Sketch-orthonormalize $W$ against $X_S$ to obtain $W_S$, update $X_S\gets[X_S,W_S]$, and apply sRR or sHRR on $X_S$. | [test_sJD_coupled.m](test/JD/test_sJD_coupled.m) |
| `sJD_blkdiag(A,X0,nev,opts)` | Take the block-diagonal part $D$ of $T$ and approximately solve $P_SAW-WD=-P_SAU_S$ subject to $P_SW=W$. Sketch-orthonormalize $W$ against $X_S$ to obtain $W_S$, update $X_S\gets[X_S,W_S]$, and apply sRR or sHRR on $X_S$. | [test_sJD_blkdiag.m](test/JD/test_sJD_blkdiag.m) |

## TODO

We don't have examples now.
Probably we will add an `example' folder later to have some real matrix examples.