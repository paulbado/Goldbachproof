# Wall II: one-mark oversupply and a uniform boundary anti-concentration cut

- **Lane/date:** ChatGPT harmonic/optimization specialist, 2026-12-31 UTC.
- **Source:** 9b24b1d78110bde28383f8cb4b831c96c6221acf, PR #121; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** strengthened exact necessary family and single-term rejection of the same certified 381-atom static profile. No global exclusion, no PSD certification, no arithmetic counterexample.

## Boundary tail and one-term cut

Write E_0=sum_j U_j n_j - (w-R)=sum_j D_j n_j-A, the nonnegative unused exponent capacity across all bins. For a top subinterval I=(U_j-e,U_j], 0<e<D_j, each of the n_j-M_I unmarked factors has unused slack at least e. Consequently

    M_I >= [n_j - floor(E_0/e)]_+.

For every nonnegative tiny score F in {1,R,Z,R^2,RZ,Z^2}, put f_F=1,d,1/2,3d^2/2,5d/6,1/2 respectively. Equation (1) of the source gives, under t1+U_j+q_F d < h with q_F=0,1,1,2,2,2 respectively,

    E[T_c F (n_j-floor(E_0/e))_+]
      <= f_F mu(c)(1+c_j/lambda_j) log(U_j/(U_j-e)).            (4)

This is an explicit uniform boundary anti-concentration estimate, not a new prime distribution theorem. In particular,

    E[T_c F n_j 1_(E_0<e)] <= RHS(4).

For fixed bin j ending strictly below h and c empty, F=1, RHS is <= e/(U_j-e), hence O(e) with constant 2/U_j if e<=U_j/2. Sending e to zero shows that in any limiting profile, E[n_j 1_(E_0=0)]=0. If several eligible bins are nonempty, summing over them controls their contributions to boundary mass. No claim for the terminal bin with U_j=h (the strict rule is essential). For a bottom subinterval (L_j,L_j+e], each unmarked factor uses at least e of *used* slack, yielding symmetrically E[T_c F (n_j-floor(A/e))_+] <= f_F mu(c)(1+c_j/lambda_j) log((L_j+e)/L_j). All inequalities are pointwise closed count bounds, so no atom at the subinterval boundary is assumed.

Proof: equation (4) is just the pointwise budget bound and the exact conditional mark expectation from the source. The anti-concentration consequence holds in the limiting transition for fixed e first, then e->0; there is no use of a P-dependent e in BV. The interpretation is useful for a grid search: discard artificial boundary atoms with eligible n_j>0, or add the one-term cuts to quantify boundary-near mass. This avoids merely tightening independent linear x_j moment budgets.

## Exact one-term obstruction

Take j=0, c empty, F=Z^2 and e=1/320, giving I=(31/320,1/10] in B0=(1/20,1/10]. Here U_0+2d=.2<h, so by the count law

    E[Z^2 M_I] = (1/2) log(32/31) = .01587434915729015....

On the certified 381-point profile used in the source, exact rational evaluation of the LHS(4), with the inherited weight-correction bound propagated in the adverse direction, gives

    E[ Z^2 (n_0-floor(320 E_0))_+ ] > .07502361854275.

Thus this single term produces an excess > .0591492693854, over 4.726 times the allowed mass. In the same normalized minimax terminology as the source, the relative oversupply is >3.72609 (the residual is unbounded above; it is not a probability). This is stronger and simpler than the 13-term normalized cut >.47578. It does not rely on the harmonic selected caps, common-flow LP, or any PSD matrix. The selected interval was suggested by testing five rational top offsets in each bin; selecting a fixed interval after computation does not weaken the analytical quantifiers (the identity holds for every fixed interval independently of how selected).

Reproduce (solver-free):

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-31-wall-II-single-mark-oversupply.py

The companion computes all quantities in Fraction arithmetic and outward reciprocal log bounds. The optional search used integer endpoint limits for exact row bounds, then floating dual proposals. Proof does not require search. The next lock is whether joint static/PSD/transport profiles can move away from these near-upper and near-lower boundary concentrations while satisfying all conditional count laws; the global first unsupported V_(16,rest)^+<=.296 remains. No actual Goldbach closure, paid API/rerun, workflow change or Lean runtime.
