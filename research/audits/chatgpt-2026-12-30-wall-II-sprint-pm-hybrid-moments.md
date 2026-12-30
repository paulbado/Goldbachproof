# Wall II sprint PM — high-moment hybrid transfer below cap 26; exclusion of both specified diffuse fields

- **Author (lane):** ChatGPT, independent coordinator/auditor for PI Idriss Olivier Bado. The sprint analytic, transfer and referee lanes remain separate; the stronger theorem below is this coordinator's derivation, not an assertion by the paid models.
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (PR #155 activation).
- **Source research commit:** f948a534a85195cd3162d977a12851023ab188db (sprint AM); #121 current at cycle start 21606b5cbda747387bb077463f968268b1ef124e. Issue #1 through 8227706647; #158, #159, #160 unchanged. #154 comments 8197521679 (original diffuse insertion), 8197575066 (audit), 8202138357 (translated insertion) read.
- **Task ID:** issue #1 / Mur II / sprint-1-PM / genuine fixed-height localized transfer.
- **Status:** proved proposed intermediate arithmetic estimate by classical inequalities with explicit positive exponent margins; excludes both *specified uniform inserted densities* in their common corner, not a shape-independent global estimate. Independent mathematical review pending. Exact exponent/finite identity checks executed, no Lean/lake available. Neither Mur II, Omega nor Goldbach is closed.
- **Dependencies:** PM artifact [52826546130](https://github.com/paulbado/Goldbachproof/actions/runs/52826546130) ID 18273780470, downloaded ZIP SHA256 bf216432c6d53bf4748fae428b0e111eca0d824eecbfa80dcc7336c3b7485c76; analytic.md, transfer.md, referee.md, memory/structure.md, memory/deficits.md, cycle.json, three usage JSONs. The proof uses the squarefree modulus splitting of transfer §§4–7, but replaces its high-conductor Cauchy + cofactor supremum by a different Hölder argument.
- **Analytic inputs:** ordinary multiplicative large sieve (Bombieri–Davenport; G. Harcos, [The additive and multiplicative large sieve inequality, Theorem 2](https://users.renyi.hu/~gharcos/large_sieve.pdf), checked statement at p.1 and proof p.2), Plancherel (hybrid version derived below), elementary shift Cauchy–Schwarz and second derivative test (Tenenbaum standard; J. Chiche-Lapierre, [Theorem 2.1.6, p.29](https://spectrum.library.concordia.ca/id/eprint/978881/4/ChicheLapierre_MSc_F2014.pdf), checked), divisor bound, PNT and partial summation for reciprocal prime asymptotics. Finite Selberg square proved below. No RH/EH, BV beyond its role in earlier project work, no averaging over heights. No access to an executable Lean environment.

## Statement — new transfer theorem HM

Let P tend to infinity through primes; 5/3<=K=log_P N<=1.68 with N even. Set Q=P^u,R=P^t,V=P^w, s=u+t, w=K-s and h=K-1. Let Qset,Rset be arbitrary subsets of prime dyads at Q,R. Restrict to

    1.397 <= s <= 1.414,       .645 <= u <= .647,
    t=s-u,                     lambda=.086=43/500.

All dyadic constants are fixed; thus q,r>P^.5 for large P and the two blocks are disjoint. Define genuine positional count and reciprocal model,

    J(N)=sum_(q in Qset,r in Rset) # {ell prime:3<=ell<=P, qr | N-ell},
    H=(P/log P)(sum_q 1/q)(sum_r 1/r).

For each fixed positive A, uniformly in N and the subsets,

    J(N) <= (1000/43+o(1)) H + O_A(P/(log P)^A).             (HM)

For full prime dyads the additive error is o(H). The coefficient 1000/43=23.25581395... is smaller than 26 and also smaller than the *insertion alone* in each of the two precise diffuse cap-26 constructions. This is a new sufficient quantitative transfer level; it does not follow from the pointwise cofactor estimates HT3/HT4 in the sprint proposal, which have ceiling <.0568 in this region.

## Proof or derivation

### 1. Smoothing, squarefree moduli and exact density

Fix epsilon_s>0 and a smooth nonnegative Psi of compact support equal to at least one on [0,1], integral <=1+epsilon_s. Fix a compact smooth W on positive reals identically one on all v/V that can contribute when Psi((N-qrv)/P) is nonzero (bounded dyadic ranges and P/N->0). For squarefree d<=P^lambda define A_d=sum_{q,r,v>=1,d|N-qrv} W(v/V) Psi((N-qrv)/P), with q,r restricted to the given prime sets, and X=P integral(Psi) sum_{q,r}1/(qr).

We prove, for fixed B>=0,

    sum_(d<=P^lambda, squarefree) tau(d)^B |A_d-X/d| << P^(1-eta0),
    eta0=1/100000,                                           (5')

for large P, with constants depending on fixed smooth functions and B. Take e=(d,N), b=d/e. Since d squarefree, (b,e)=1,(b,N)=1. Since q,r>d, their residue classes are units. The congruence is precisely v=e z, qrz=N/e mod b. Expand in characters mod b with coefficient 1/phi(b). A primitive inducing character chi of conductor f|b multiplies the indicator (z,b/f)=1; remove it by Mobius inversion z=c n, c|b/f. Then Z=V/(ec), x=log_P(ec), a=log_P f and x+a<=lambda. Character factors outside the three polynomials have modulus <=1. The principal integral on this term is P/(qrec) integral(Psi); summing principal terms gives exactly X/d because

    phi(b)^(-1) sum_(c|b) mu(c)/c = 1/b.

This identity includes all d sharing prime factors with N and the case d=1. The principal cofactor polynomial in the error is the sum minus its continuous integral; do not drop nonreduced d.

Put Phi(y)=Psi((N/P)(1-y)). Mellin integration by parts gives |Phi_hat(i tau)| <<_j (P/N)(1+P|tau|/N)^(-j). Each summand factors into prime polynomials A_Q,A_R and C_Z=sum_n W(n/Z)chi(n)n^(-i tau), with harmless unit-modulus powers. Principal discrepancy means subtract integral from C_Z. All relevant support lengths are fixed multiples of Q,R,Z. For fixed e,c, summing over b multiples of fc with tau(eb)^B weights costs at most P^{o(1)}/(fc): use 1/phi(b)<=P^{o(1)}/b, and harmonic sum over b/(fc). Extract 1/f in conductor block f~P^a. The remaining 1/c keeps the c-sum harmonic; summing over e|N costs P^{o(1)}. This is why there is no uncharged P^lambda loss from the imprimitive terms. Nonprincipal errors and principal discrepancy are treated below.

After normalization by Q,R,Z and multiplication by P/N, a conductor-frequency block contributes at most P^(1-x-a+o(1)) times the integrated normalized triple product over the primitive conductors f~P^a (and factor 1/c still available in the outer sum). The high-frequency tail |tau|>P^(h+eps), eps=1/100000, is negligible from the Mellin estimate: the trivial bound for the integral of normalized polynomials is O(P^(2a+theta)) on a block T=P^theta, so choose fixed j with j eps greater than 2 (then sum the geometrically decaying higher blocks). This also covers principal integrals.

### 2. A different high-conductor estimate: use the third, second and sixth moments

For a Dirichlet polynomial supported n~X0, the hybrid large sieve is

    sum_(f<=F0) sum_chi^* int_|tau|<=T |sum a_n chi(n)n^(-i tau)|² d tau
      << (X0+F0² T) sum |a_n|².                              (LS)

For completeness derive it from the ordinary multiplicative large sieve: form short sums with |log n-y|<=1/(10T) for T>=1. The Fourier multiplier of this short interval has magnitude >>1/T for |tau|<=T. Plancherel thus bounds the LHS by O(T²) times the integral in y of the squared short sums, summed over characters. Each short interval in n has O(1+X0/T) length. The multiplicative LS bounds each integral by (F0²+1+X0/T) times coefficient energy; each n is included over a y-interval of length 1/(5T). This gives (LS), with 1 absorbed since F0>=1. The ordinary LS theorem has the extra weight f/phi(f)>=1 which can be dropped. No independence between A_Q,A_R,C_Z is assumed.

Normalize A=A_Q/Q, B=A_R/R, C=C_Z/Z. Write D=theta+2a for T=P^theta. For any fixed positive integer k, applying (LS) to the kth power of any of these polynomials yields

    integral |A|^(2k) <= P^((D-k u)_++o(1)),
    integral |B|^(2k) <= P^((D-k t)_++o(1)),
    integral |C|^(2k) <= P^((D-k(w-x))_++o(1)).               (6)

All integrals here are over the same conductor block, primitive characters and Mellin interval. The coefficients of a kth power, before normalization, are bounded by a fixed k-fold divisor function times a fixed weight bound; squared sum O(X0^(k+o(1))) on a fixed-multiple interval of length X0^k. This remains valid for arbitrary subsets of primes and any fixed smooth cofactor W. For a>=.01 every f in the block is nonprincipal for sufficiently large P, so no subtraction term arises.

Apply Holder with exponents (3,2,6), then interpolate the third moment of A between its second and fourth moments **on this same measure space**:

    integral |ABC|
      <= (integral |A|^2)^(1/6) (integral |A|^4)^(1/6)
         (integral |B|^2)^(1/2) (integral |C|^6)^(1/6).       (7)

It follows that the error exponent relative to P is at most

    E_H = [(D-u)_+ + (D-2u)_+ + 3(D-t)_+ + (D-3(w-x))_+]/6
          -a-x.                                              (8)

This is not the Cauchy/supremum exponent (13) of transfer.md; specifically it does not require the impossible g>.0366 at a~1/13. The term in x has Lipschitz slope at most -1/2, so set x=0 for an upper bound. The expression is nondecreasing in theta and convex in each of K,s,u,a at theta=h; in fact a convex sum of positive parts of affine functions minus an affine function. Thus over the full rectangular K,s,u ranges and .01<=a<=.086 it suffices to check the 16 vertices. Exact Fraction certificate gives maximum -1/3000 at K=1.68,s=1.414,u=.647,a=.086. Increasing theta from h to h+eps increases (8) by at most eps, leaving < -3/10000. The bound also holds for theta=0 (T=O(1)); the exponent formulas are used only for dyadic positive frequency scales T>=1.

### 3. Small-conductor end: one difference, with exact overlap margins

For 0<=a<=.01 use the ordinary hybrid Cauchy bound

    integral |AB| <= P^([(D-u)_++(D-t)_+]/2+o(1)),
    E_C=max(-a,(theta-u)/2,theta-s/2+a).
    
After multiplication by the cofactor sup bound P^-g the relative exponent is E_C-x-g. We need only the *first* conductor-preserving difference, not HT4. For chi modulo f, use shifts jf (1<=j<=H1): shift Cauchy--Schwarz, with H1 f <<Z, yields

    |C|² <= P^{o(1)} [1/H1 + sqrt(T f H1/Z³) + sqrt(Z/(T f H1))].

Indeed chi(n+jf) conjugate(chi(n))=1_(n,f)=1. Remove the coprimality indicator by Mobius on divisors of f, then the phase difference tau(log(n+jf)-log n) has second derivative comparable to T j f/Z³. On each arithmetic subsequence the second derivative multiplies by the squared step, length divides by the step, and the bound is no larger than a constant times the unrestricted bound. Partial summation handles the two fixed smooth cutoff factors. Summing the divisor counts costs P^{o(1)}. Averaging the j powers ±1/2 and setting H1~P^(2g) proves sufficient conditions

    6g<3(w-x)-theta-a,  2g<theta+a-(w-x),  2g<w-x-a.          (9)

If principal, for polynomially large T the integral removed from C is rapidly decreasing to any power by integration by parts. The same derivative bound covers the discrepancy. For bounded or very small T use elementary summation instead.

**High theta (.55<=theta<=h+eps).** Put G=(h-u)/2>0. Then E_C<=G+eps since theta-s/2+a<0 (checked over corners). The smallest margin 3w-h-.01-6G over the 8 K,s,u vertices is exactly .003. G<=.0175. Take delta=1/20000. If x>=G+eps+delta, use the trivial bound. Otherwise choose g=max(0,G+eps-x)+delta. The first condition (9) has remaining numerator >=.003-7eps-9delta>.002; when x<=G+eps the favorable extra term is +3x, and when x>G+eps use x<=G+eps+delta. The last two conditions follow respectively from .55-w_max>2(G_max+eps+delta), w_min-G_max-eps-delta-.01>2(G_max+eps+delta). Thus E_C-x-g<=-delta.

**Low theta (0<=theta<=.55).** Here E_C=-a, since the other two branches are < -.01. If x+a>=.002, trivial cofactor bound suffices. Otherwise z_0=w-x>=w_min-.002, a<.002. For theta<=.15, ordinary periodicity for nonprincipal chi followed by summation by parts gives |C_Z|<<f(1+T), since complete periods sum to zero; for principal discrepancy |C_Z-integral|<<1+T. This saves at least .09. For .15<=theta<=.42, separate the residue progressions modulo f, apply the second derivative test, and normalize to get |C|<<P^{o(1)}(f sqrt(T)/Z+1/sqrt(T)), saving >.03. Principal integral rapidly decreases. For .42<=theta<=.55, (9) with g=.003 holds with strict margins. All these bounds combine with E_C=-a. The principal case f=1 is included (use sum-minus-integral in the initial low range).

The exact corner checks are in the companion. Every error block therefore has a fixed saving at least delta=.00005 before P^{o(1)} losses, which absorb divisor powers, block coverings and harmonic outer sums. The weaker eta0=.00001 in (5') is safe after increasing P. No explicit universal P0 has been computed. This proves (5') and all coprimality/parameter uniformity used in it.

### 4. One-root upper-bound square (derive its normalization)

Let D_s=P^(lambda/2), and choose real weights lambda_d supported on squarefree d<D_s, lambda_1=1. They majorize prime labels ell>=D_s by (sum_(d|ell)lambda_d)^2=1. The main quadratic norm is

    sum_{d,e} lambda_d lambda_e/[d,e]
      = sum_l phi(l) y_l²,   y_l=sum_{l|d} lambda_d/d.

Mobius inversion gives 1=sum_l mu(l)y_l. Let G(D_s)=sum_{l<D_s} mu²(l)/phi(l). Choosing y_l=mu(l)/(phi(l)G(D_s)) attains 1/G by Cauchy. Inverting gives |lambda_d|=(d/phi(d))G_d(D_s/d)/G<=1 (for squarefree d), where G_d sums only terms coprime to d. Indeed G contains all terms e m with e|d, m<D_s/d and (m,d)=1, giving sum_{e|d}1/phi(e)=d/phi(d). The lcm coefficients are then bounded by 3^{omega(l)}=tau_3(l). Apply (5') with B=2, which dominates tau_3 on squarefree l, since 3^omega<=4^omega. The main term is X/G and error O(P^(1-eta0)).

Here G(D_s)=log D_s+O(1): convolve mu²(n)/phi(n) with the inverse of 1/n. The resulting multiplicative function has values 1/[p(p-1)], -1/[p(p-1)], 0 on p,p²,p^k(k>=3), respectively. Its absolute and log-weighted sums converge and its sum is 1, by Euler products, which proves the displayed normalization by the harmonic sum. Thus the main coefficient is 2/lambda. Genuine prime labels ell<D_s cost O(D_s) because distinct pairs are bounded per row (all q,r>P^.5; even with q,r> P^.64 no third such factor is possible at these heights). Smoothing majorizes the interval. For each fixed epsilon_s the limsup upper coefficient is (1+epsilon_s)2/lambda, with an additive power error uniform over the subsets. First take P large, then epsilon_s down to zero (or choose it tending slowly to zero uniformly); this yields (HM), including O_A(P/log^A P). For a full dyad H is of order P/log³ P by PNT, so the additive error disappears relative to H. The argument is at one fixed N, uniformly over the interval; no height averaging or exceptional set.

## Quantitative gain / two specific relaxed fields excluded

The original cap-26 uniform insertion (#154 comment 8197521679) has mass f=.875, support u in [.501,.647], s in [1.295,1.414]. Its insertion-only normalized density in du ds is f/(.146*.119); relative to H density 1/[u(s-u)] it is at least 30315/1241 = 24.42788074 on our corner (u(s-u)>=.645*(1.397-.645)). The exact gap above the new cap is 62545/53363 >1.1720. On the strict interior rectangle [.6451,.6469] x [1.3971,1.4139], the insertion alone exceeds the genuine upper density by an integrated normalized mass >=788067/10784662300 > .00007307.

Importantly, the **translated** field (#154 comment 8202138357), designed to avoid the formerly proposed [1.410,1.414] test, is not spared. Its f=.866, support [.501,.6454] x [1.291,1.4099] yields insertion-only relative density >=10501116/429229 >24.4650 on the overlap. Gap >1.2092 over 1000/43. On [.6451,.6453] x [1.3971,1.4098], the normalized integrated excess >=708627869/111903863361000 > .00000633. We choose strict interior rectangles to avoid dyadic-edge displacement O(1/log P). Summing the uniform per-dyad arithmetic bound over O(log² P) boxes, then using prime reciprocal Riemann sums, gives the genuine continuum upper density on any fixed such rectangle; the additive error is negligible by choosing A large, and m~P/log P. The coordinate change (u,t) to (u,s) has Jacobian 1, with q/r intervals disjoint, so no factor of two is introduced. Hence **neither specified uniform-density construction can be a genuine asymptotic arithmetic incidence field**. Both remain valid relaxed constructions under their original constraints; the new arithmetic cap supplies a previously absent constraint.

These losses are small positive numbers on fixed rectangles; they are not a reduction of the global cost, and a different insertion distribution or other actual fields could evade this local cap. In particular do not equate 23.2558 with a global bound for the entire core. The proof addresses the specific obstruction HT-O of transfer §12 by a different estimation (7); it does not contradict the impossibility of reaching cap 26 via the earlier sufficient conditions HT3/HT4.

## Separate audit of the PM lanes and referee

- **Transfer lane:** checked squarefree split, local 1/d density, primitive character weights, exact hybrid exponent, one-difference conditions, and finite sieve through the independently derived proof above. The original fourth-derivative endpoint argument was read and compared to the referee, not certified in all its details; it is unnecessary for HM. Referee's assessment of its gap at a=.077 is consistent with Cauchy/supremum, but it does not apply to (7).
- **Analytic lane:** rederived the mixed mean-value inequalities (analytic §3). In its large-values step on one-separated frequencies, normalized vector scalar products for differences <=cQ are O(1/|h|), larger differences O(sqrt(|h|)/Q+1/sqrt(|h|)) by the first/second tests. In an interval of length c' Q² P^-4a the latter has size O(sqrt(c')P^-2a) whenever that interval reaches cQ, so choose c' small and absorb the off-diagonal term in the dual inequality; the short harmonic part costs O(log P). Partitioning yields the reported two-term count; for a>=u/4 the ordinary discrete mean value suffices. With z=.681, b>=.008, the claimed threatening level set leads, in case A, to 5u<=4z+.012=2.736, contradicting u>=.55, and in case B to 3u<=2z+.008+2(z-2w+.00002)_+<=1.49204, contradicting u>=.5. The cofactor moment bound is on the full normalized twist of length V/g (not a separate moment sum over each residue progression). The third derivative direct bound follows from the elementary shift with H~M/T^(1/3) on each progression of length M, valid here T<M³. This checks the pivotal mixed-region mechanism and associated constants, but not an exhaustive independent formalization of the full Type I theorem.
- The exact Vaughan convolution identity was also reconstructed and tested on 18 small genuine position examples, with log weights represented by formal prime-log basis and rational coefficients, so no floating equality tolerance. Short terms consume modulus at most U² and are consistent with the proposed Type I bound. The signed Type II target .67P remains unsupported over the analytic lane's much larger D grid; HM is an upper-bound sieve on a small corner, not its signed estimate. The broader 82.8% coverage and .679P stress threshold remain as in the referee, not claimed proved by HM. The referee's integrality caveat for two-column elimination remains necessary. Do not transfer the local estimate into the global 16-group statistic without its grouping and clipping definitions; .28 and .296 refer to different prior certificate interfaces.
- **Structure/deficits:** carried memory files were read previously in the AM run; their reported invariants, sparse descending chain and multiply shared component remain separate. The AM independent audit f948a53 and #159 already identify the interval restriction, exact rank certificate and determinant-shell packing. PM does not add a structure/deficits proposal and HM does not exclude the forced-grid family in general.

## First unsupported estimate / next action

Extend this new high-moment method or combine it with the remaining genuine geometry to bound a sufficiently large aggregate, not merely the old stress fields. A new relaxed model with adaptive support must now satisfy cap 1000/43 on the displayed corner (and the older positive-slab/interface bounds elsewhere). The first unsupported global estimate remains V_(16,rest)^+<=.296 at delta=1/3000 and S=1.10; MV+H++ 3.244 (3.121 conditional), F=3.008, threshold 7/6 unchanged. No effective threshold P0, Mur II, Lemma Omega or binary Goldbach closure.

Exact companion commit 8c39a0641d4b2120011ee3fdb12e44a8783f3099 checks every rectangle vertex, overlap margins, both integrated deficits, 593400 finite modular cases and 18 formal-log signed identities. Finite tests are checks of identities and constants, not distribution estimates or a proof by enumeration. No executable Lean/lake.

## Sprint cost / operations

PM completed; GitHub artifact created 20:00:10 UTC, previously not returned in the 19:14 read. cycle.json slot pm, errors empty, roles analytic/transfer/referee completed at the same main SHA. Their estimates are respectively USD .905032 (41537 tokens), .863480 (40675), .139974 (32679), total USD 1.908486 and 114891 tokens. AM USD 1.463318 / 95923 tokens. Cumulative observed 6 calls, USD 3.371804 and 210814 tokens, below 42 calls and calculated ceiling USD 50.904 (planning USD 60). Per-slot estimated guard USD 3.636, no observed anomaly or errors. These are workflow estimates, not a provider bill or enforced spending limit. No paid call, rerun, workflow or budget edits, no write to main.
