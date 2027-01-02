# Mur II — high-product adaptive TV is impossible, but coarse adaptive dispersion extends beyond P

- **Lane/PI/date:** ChatGPT harmonic/transfer, PI Idriss Olivier Bado, 2027-01-02 UTC.
- **Sources:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR #121 7adcb2a8e52bcdaf23af43b725db8ba55c81870c. Parent wallii-adaptive-tv-20270102.md, harmonic01-double-large-sieve-20270101.md, spectral02-sparse-set-collision-20270101.md. We retain their exact distinction between fixed radius P and moving radius N; here P fixed.
- **Status:** two unconditional paper results: precise every-height counter-obstruction to unconstrained high-product adaptive discrepancy; positive high-product dispersion for arbitrary masks constant on a fixed polynomial-size partition, outside a quantitative exceptional set in any prescribed height interval. Not pointwise Wall II, not an extension to all per-modulus masks; not a proof of F, HT3 or Ω.
- **Dependencies audited:** Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 Eq.(1.4), p.119, primary https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (opened and equation verified; dual follows by operator norm of the adjoint). Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, Theorem 9 (3.32), p.71, primary https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf, theta(x)<1.01624x for x>0 (opened and verified). Weighted Mertens asymptotic proved directly from this latter bound below, ordinary PNT only for m >= P/(2 log P), and previous single-modulus case of the adaptive sparse-collision theorem in parent 7adcb2a8.

## 1. Exact obstruction using actual rows, not a fake model

P>2 prime, I odd primes <=P, m=|I|=pi(P)-1, even P<N<P². Fix 1/2<alpha<theta<1. Let Q0 denote the odd primes in (P^alpha,P^theta]. Let D be any family of unordered distinct pairs q<r from Q0, d=qr, w_d=t_q t_r, t_q=log q/log P, and define
    C_N(d)=#{ell in I: d | N-ell},
    x_d=w_d C_N(d)/m, b_d=w_d/d,
    X=sum_D x_d, B=sum_D b_d, T=sum_D|x_d-b_d|.
Every d>P, so C_N(d) is 0 or 1 (two different labels differ in absolute value by <P). Every actual complement n=N-ell<P² has at most 3 distinct prime divisors exceeding sqrt(P), since a product of 4 exceeds P². Thus at most 3m distinct d are occupied (with C_N(d)=1), and for nonempty D with Dmin=min D>=P^(2alpha), the exact identity and inequality are
    T = B+X - 2 O, O=sum_{d:C_N(d)=1} b_d;
    O <= (m/Dmin) X;
    T >= B+(1-2m/Dmin) X >= B                         (1)
for sufficiently large P (indeed 2m<=Dmin). This also gives an adverse mask f_N(d)=1_{C_N(d)=0}, for which
    |sum_D f_N(d)(x_d-b_d)|=B-O >=B-3m/Dmin.           (2)
No distribution hypothesis is used; the discrepancy is *forced by support sparsity*. Varying f_N after studying all true rows is already allowed in the parent adaptive theorem, and (2) proves that its quantifier with error o(1) CANNOT survive the transition to d>P^(1+delta) among all high pairs.

Take D the full pair family, alpha=.60 and theta=.70. Then d<=P^1.40, safely below N in Wall II (N>=P^(5/3)). Weighted Mertens gives
    B=1/2[(sum_Q0 t_q/q)^2-sum_Q0 (t_q/q)^2] -> .005.   (3)
For self-contained verification of Mertens used here: for integers u>=2,
    log(u!)/u = sum_{p^k<=u} [floor(u/p^k)/u] log p
              = sum_{p<=u} log p/p + O(1).
Indeed the floor error is <=psi(u)/u=O(1) by psi(u)=sum_{k>=1}theta(u^(1/k)) <=1.01624[u+sqrt(u)log_2 u], and k>=2 reciprocal contributions are bounded by the convergent sum over integers >=2 of log n/[n(n-1)]. Elementary integral bounds on log(u!) yield log(u!)/u=log u+O(1). For arbitrary real u>=2 use its floor, changing log u by O(1). Therefore sum_{P^alpha<q<=P^theta} t_q/q=theta-alpha+O(1/log P). The diagonal term in (3) is <=P^(-alpha) sum_Q0 t_q/q=o(1). This proves (3) without citing unverified primary Mertens text.

Consequences: for every even N in sector, not merely exceptional N, T>=.005-o(1). Empty-modulus mask has error >=.005-o(1), since 3m/P^1.20=O(P^(-.20)). An algorithm with arbitrary adaptive d-mask errors tending to zero for these high product pairs is false independently of any conjectural saturation.

### Fine-grid version (necessary mesh restriction)

Fix an arbitrary partition D=disjoint union D_j, j=1,...,J, independent of N. Write x_j=sum_Dj x_d,b_j=sum_Dj b_d, bmax=max_j b_j, W(N)=sum_j|x_j-b_j|. At most 3m cells occupied. Consequently
    W(N)=B+X-2 sum_j min(x_j,b_j)
          >= B+X-2 min(B,3m bmax).                    (4)
Mask only empty cells gives discrepancy at least B-min(B,3m bmax). For any fixed partition with bmax=o(1/m) this is >=B-o(1), even though mask is constant on cells. For a partition by additive prime boxes of side H0 (q,r grouped separately each into intervals of H0 integers), bmax <=(H0+1)^2/P^(2alpha) by ignoring primality and w<=1. If alpha=.60, theta=.70, H0<=P^(.10-delta) for a fixed 0<delta<.10, then 3m bmax=O(P^(-2delta))=o(1). No fine-grid adaptive TV law in that regime; the upper mesh complexity below is deliberately much smaller. More invariantly, a partition into J>>m equal-baseline-mass cells has this obstacle. This is an arithmetic counter-obstruction, not a statement that cut norm for arbitrary individual-prime masks necessarily fails.

## 2. Positive result for coarser partitions ABOVE P

Let alpha,theta,D,w,x,b as in section 1; require d<=Q=P^beta for fixed beta>1 (may simply set beta=2theta). Fix any partition of D into J cells independently of N (arbitrary; may depend on P and on the prime moduli). Set L=log P and
    H1=sum_{q in Q0} t_q/q,
    B2_j=sum_{d in D_j} w_d²/d, B2=sum_j B2_j,
    S(y)=m^(-1)sum_{ell in I} e(-ell y),
    Z_d(N)=d^(-1)sum_{a mod d,(a,d)=1} S(a/d)e(aN/d),
    Z_j(N)=sum_{d in D_j} w_d Z_d(N).

**Exact norm gain for high d:** by additive orthogonality all labels are distinct mod d>P, hence
    sum_{a mod d}|S(a/d)|²=d/m.
In particular primitive coefficient square sum in cell j is <=B2_j/m. For any interval of H consecutive integer heights, reduced fractions a/d occurring within a cell are distinct by reduced denominator and separated on circle by >=1/Q². MV dual (adjoint of Eq.(1.4)) gives the finite bound
    sum_{N in interval}|Z_j(N)|² <=(H+Q²) B2_j/m.
By L² triangle inequality and then Cauchy,
    sum_{N in interval}(sum_j |Z_j(N)|)^2
      <= (H+Q²)/m * (sum_j sqrt(B2_j))²
      <= J(H+Q²)B2/m.                                  (5)
This uses neither primal dyadic large sieve nor the sparse-collision absorption that fails at high d. Cross-cell independence not assumed. The first expression in (5) saves when the cells have unequal masses.

**Exact control of lower Fourier modes** by parent adaptive theorem. q,r prime distinct, CRT partitions additive frequencies:
    C_N(qr)/m -1/(qr)
     = Z_(qr)(N)+(C_N(q)/m-1/q)/r+(C_N(r)/m-1/r)/q.
(This is equality of real numbers for all N, no reduced-residue hypothesis.) Therefore
    sum_j|x_j-b_j-Z_j(N)| <= H1 Tsingle(N),
    Tsingle(N)=sum_{q in Q0}t_q |C_N(q)/m-1/q|.         (6)
Proof: triangle, group first by q, then multiply each error by sum of eligible t_r/r<=H1. A pair contributes once for each endpoint exactly as in CRT. For L>=2, partial summation Rosser–Schoenfeld yields H1<=1.01624(1+theta L)/L<=1.52436<2, and B2<=H1²/2<2 (as w<=1 and sum pairs w/d<=H1²/2).

Fix polynomial height range [1,P^A], A>=1. For any interval of H consecutive integer heights inside this range, and any tau,lambda>0 with H1 lambda<=tau/2, (5),(6) yield (if Tsingle>=lambda we count those separately)
    #{N: W(N)>=tau}
       <= #{N in [1,P^A]: Tsingle(N)>=lambda}
          + 4(H+Q²)/(m tau²)*(sum_j sqrt(B2_j))².       (7)
Previous parent single-mode theorem takes gamma=1/2, beta=theta<1; its family at that cutoff consists only of primes (any product of two >=P). Thus for lambda=P^(-2a), 0<a<(1-theta)/4, parent gives first term <=20480 P^(2theta-1+4a) for sufficiently large P depending on A,theta,a. With tau=P^(-a), H1 lambda<=tau/2 eventually. This proves for all sufficiently large P the explicit inequality
    #{N: W(N)>=P^(-a)}
      <= 20480 P^(2theta-1+4a) + 4J(H+P^(2beta))B2 P^(2a)/m.       (8)
The quantifier is simultaneously for every choice of mask f_N(d) that is constant on each fixed cell, arbitrary real cell coefficients in [-1,1], allowed to inspect actual data before selection; the corresponding error in signed aggregate <=W(N). The fine-block obstruction does not contradict (8), since J too large renders it vacuous.

Concrete extensions beyond P:
* alpha=.55,theta=.60,beta=1.20, J<=P^.20, a=.01. In any interval of H comparable to P^(5/3) within polynomial range, (8) is O(P^1.62 log P) exceptions. Indeed 2theta-1+4a=.24; 2beta-1+.20+.02=1.62. Since 1.62<5/3, outside an asymptotically vanishing fraction, grouped TV <P^(-.01) for all adaptive coarse masks. Every modulus d>P^1.10.
* alpha=.60,theta=.65,beta=1.30,J<=P^.02, a=.01. Same bound O(P^1.64 log P), all d>P^1.20. Whole band covers high-high products, albeit not terminal ones >=P^(4/3).
* In general, if J<=P^kappa, H~P^h with h>2beta-1+kappa+2a and kappa+2a<1, then (8)/H->0 provided h also exceeds the single-mode exceptional exponent. All exponents strict. A more general threshold follows directly from (7).

These are high-product dispersion statements with actual prime labels, above P; previous low-product adaptive theorem did not permit them. They are interval density estimates, not the global sparse exceptional cardinal <=P^.56 from the low-product theorem. A fixed partition may be arbitrarily defined, but one cannot select it after N (trivial two-cell present/absent partition would contradict section 1). In the examples baseline B tends to (theta-alpha)^2/2, a fixed positive constant, so the o(1) grouped TV has nontrivial content.

## 3. Numerical diagnostics and precise remaining lock

Companion high_product_tv_barrier_0507.py uses exact rational weight surrogate floor(1024 log_P q)/1024, pairs [P^.60,P^.70] selected by exact powers, 320 actual sampled even heights near N=P^(5/3), 909680 occupancy/box checks up to P=50021. All identities and inequalities (1),(2),(4) passed. At P=50021, 15225 pairs, B=.00463303377, min T over 40 samples=.00814344010, min empty-box discrepancy=.00460659080. H0=floor P^.05=1 throughout sampled sizes; no asymptotic grid numerical claim.

Companion high_product_coarse_adaptive_0507.py uses rational weight surrogate floor(256 log_P q)/256 and exact q exponent tests, sample P through 5003; verified 511 primitive norms using exact Ramanujan expansion, 61320 CRT decompositions, 720 exact per-height grouped lower-mode/Cauchy tests, 18 dual interval checks. All passed. Energy formula employed is sum_{a*}|S(a/d)|²=(dm-q E_q-r E_r +m²)/m² where E_q=sum_{r mod q}C_r(q)^2, etc., from c_d(delta)=(q1_{q|delta}-1)(r1_{r|delta}-1). LS inequality is mathematically proved, finite tests simply check algebra and weak finite bounds; no empirical proof of density or pointwise claims.

No Lean executable locally; algebraic identities suitable for adjacent Lean module but not represented as formalized. Parent sparse TV theorem's mathematical prerequisites, not its unproved analytic formalization, used here. No API paid calls, no rerun, no main/workflow edits.

**First unsupported lock:** eliminate the exceptional heights in (8), extend positive high-product estimate toward beta>=4/3 (K=5/3) and arbitrary moving *coarse* partition selected by arithmetic constraints without violating the fine-mask obstruction. Merely improving coefficient estimates cannot restore unrestricted high-product TV, since that is refuted by (1)–(4). This does not yet provide the pointwise M2/M3 bound required by Mur II, and nothing follows for Ω from it.
