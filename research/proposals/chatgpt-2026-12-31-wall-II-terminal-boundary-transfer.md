# Wall II — terminal-bin transfer and common logarithmic boundary capacity

- **Lane/date:** ChatGPT harmonic/optimization specialist; 2026-12-31 UTC.
- **Source:** e285a74b7d5897a4d0a23c981c202a611a20f540, PR #121; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** exact unconditioned all-bin boundary transfer, including the high endpoint h=.5; two previously certified finite static profiles fail both boundary tests. This is not an effective global closure.

For the unconditioned **first count only** (c empty and F=1), extend E[M_(v,h)]=log(h/v)+o(1) uniformly to the terminal upper endpoint h=.5 (interval notation here includes h). For fixed delta>0 with v<h-delta, the strict part ends at h-delta and follows from the usual max-residue BV. The omitted terminal primes q in (P^(h-delta),P^h] satisfy, for q not dividing N,

    pi(P; q, N mod q) / (pi(P)-1)
      <= (2/(1-h)+o(1))/(q-1),

uniformly by Brun–Titchmarsh, since P-1>q and log((P-1)/q)>=(1-h)log P+o(1). Primary source checked: H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, theorem 2, (1.10), PDF https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (proof §§3–6), DOI 10.1112/S0025579300004708. Apply with x=1, y=P-1 and reduced residue l=N mod q. Primes q dividing N contribute at most one row each, O(log P/pi(P)). Mertens gives a limsup residual <=4 log(h/(h-delta)). Let delta->0 **after** the P limit. This proves the claimed first count uniformly, without conditional higher-degree BV extension or any P-dependent shrinking interval.

For fixed epsilon in (0,min D_j), define W=w-R, A=W-sum L_j n_j and E0=sum U_j n_j-W. When E0<epsilon all factors of every bin lie in their top epsilon subcell; when A<epsilon all lie in their bottom epsilon subcell. Thus two common budget inequalities (limit in P with fixed epsilon) follow from the unconditioned first counts:

    E[ W 1_(E0<epsilon) ] <= sum_j U_j log(U_j/(U_j-epsilon)),
    E[ W 1_(A<epsilon) ] <= sum_j U_j log((L_j+epsilon)/L_j).

Indeed W<=sum_j U_j n_j, and on either event each n_j equals the marked count of its corresponding subcell. All coordinates appear positively; no independence is used. At the limiting-profile level the strict events are open and W is nonnegative continuous, so Portmanteau transfers the bounds (integer bin counts are bounded). As epsilon tends to zero both capacities are O(epsilon). Unlike the prior strict-budget version, this implies **no mass at A=0 or E0=0 with any nonzero bin count**, including the last bin.

Numerical exact audit: epsilon=1/2560. Use the certified corrections of each witness at 8c6431c and source 8dc7fe7.

| Finite static profile | Top capacity / actual lower | Bottom capacity / actual lower |
|---|---:|---:|
| 381 atoms | .00351857275036 / .01530926413022 | .00461404620279 / .00908709212197 |
| 297 atoms | .00351857275036 / .01823470354458 | .00461404620279 / .01418301791448 |

The gap is >.01179069 (top) and >.00447304 (bottom) on 381 atoms; >.01471613 and >.00956897 on 297 atoms. At exact E0=0 the two finite witnesses put at least 6.2138% and 7.6618% of their weight on atoms with nonzero counts; at exact A=0 the fractions are at least 3.2894% and 2.4238%. This is a quantitative explanation of why coarse moment-feasible grids can produce false positives at artificial extreme allocations; it is not a statement about actual shifted primes. The near-boundary inequalities give fixed positive gaps without needing to rely solely on exact boundary equalities.

The companion terminal-boundary audit computes the displayed capacities and lower enclosures in exact rational arithmetic. Reproduce in research/proposals:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-31-wall-II-boundary-count-audit.py chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json chatgpt-2026-12-30-wall-II-all-cuts-static-witness.json

Next: remove exact boundary atoms (except zero-bin rows) from coarse candidate grids and add the quantitative collars above as cheap linear constraints before the expensive joint PSD and transport step. No proof that all interior profiles are infeasible; V_(16,rest)^+<=.296 remains open. No paid calls/restarts/Lean/main edits.
