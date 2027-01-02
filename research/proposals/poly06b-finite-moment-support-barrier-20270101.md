# Mur II — finite-degree obstruction to replacing every low moment by its complete reciprocal value

- PI Idriss Olivier Bado, polymath lane, 1 January 2027 06 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 44c574a76bddc2d7825f8e198d8eb5536a59c4a3, arith05 b115662d411bb4f7454e9f07df232f6850357ad0; continuation of poly06 low-only moments in same cycle.
- Status: proved elementary finite-dimensional counter-obstruction to *all-degree exact reciprocal moment substitution* for narrow arithmetic rows. This is an obstruction to stronger premises, not to Goldbach, and no implication about F. No new numerical theorem about primes, no calls/reruns/main edit.

Let M_0=1 and M_k=sum_(j=1)^k binom(k-1,j-1) M_(k-j)/j be the complete reciprocal moments for the normalized low factor-log sum Y=S_c/c in arith05. In actual narrow rows, S_c<=sum of distinct prime log marks<=log_P(N-ell)<=K1=1.6687, hence 0<=Y<=B=K1/c, whether labels are prime or not. For every fixed c listed, those full reciprocal moments cannot be asymptotically exact simultaneously through the indicated finite degree; at least one moment has a strict positive relative error:

| c | degree d | rigorous lower bound for max_(j<=d) abs(E Y^j/M_j−1) |
|---:|---:|---:|
| .068 | 61 | 4.75e-32 |
| .069 | 60 | 1.77e-31 |
| .071 | 58 | 1.77e-30 |
| .074 | 55 | 2.04e-29 |

The bounds hold for ANY probability law supported on [0,B]. The tiny constants are explicit and not intended for practical thresholds. The assertion does not say the degree is optimal.

Proof: for any s∈{0,1}, real polynomial p(y)=sum_(i=0)^n u_i y^i, we have y^s (B-y) p(y)^2>=0 on [0,B]. Thus its expectation is nonnegative. Under the complete reciprocal substitution E Y^j=M_j this expectation becomes u^T C u, C_ij=B M_(i+j+s)-M_(i+j+s+1). The companion script forms C over exact rationals and computes LDL^t. All pivots D_0,...,D_(n-1) strictly positive and D_n strictly negative for (c,s,n) in (.068,0,30),(.069,1,29),(.071,1,28),(.074,0,27). Take the rational vector satisfying L^t u=e_n, which is constructed by back substitution with u_n=1. Then exact expectation under reciprocal substitution is D_n<0. Let coefficients q_j of Q(y)=y^s(B-y)p(y)^2 (degree 2n+s+1) be formed exactly. For any true law with max relative moment error <=epsilon,

   0 <= E Q <= sum q_j M_j + epsilon sum abs(q_j) M_j.

Therefore epsilon >= -D_n/(sum abs(q_j) M_j); exact rational comparison establishes the displayed strict margins. The certificate constructs the polynomial, not only eigenvalue estimates. Verified finite calculations, no asymptotic premise beyond the support bound; no external reference needed (recurrence from partitions proved in arith05). Lean absent.

This explains a limit on extending the new poly06 exact low moment countermodel from degree 11 to arbitrary fixed degrees. For a genuine proof use controlled BV-corner moment errors, truncated laws, or additional structure instead of silently assuming the infinite independent Bernoulli law fits into the deterministic row log budget. At the presently needed degree 10 this obstruction does not intervene. First lock remains actual-prime uniform angular exclusion or F/saturation coupling; no claim of closure.
