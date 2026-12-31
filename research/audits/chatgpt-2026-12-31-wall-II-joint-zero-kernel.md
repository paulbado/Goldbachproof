# Wall II: common-zero kernel and joint cofactor moments extend the local prime cap to t>=0.6801

- PI Idriss Olivier Bado; 31 December 2026 UTC, independent sieve lane.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; start research commit 08aa90641015f470e0a30fb38f75b3296a4e3fcc. Dependencies: squarefree/Mellin/hybrid LS/Selberg reconstruction in research/audits/chatgpt-2026-12-30-wall-II-mixed-LS-bands.md at a34197046a248dc80f67abe679416f5fb7d208c0 (blob 450f8c0a1ee477d354433c499bdf66494b5a5f18), preceding source 9a6a255abb919511f1b4e60bc5d7113f275bc9f7 and coordinator high-t referee at 08aa9064. In particular, rely on the inherited exact squarefree congruence reduction; it is repeated operationally below but not independently reconstructed from scratch.
- Status: strengthened local asymptotic arithmetic estimate with new proof, pending independent review of the full analytic and inherited reductions. No claim of global Wall II, Lemma Omega, Goldbach, finite effective cutoff or certification. No paid API/rerun or main edit. Lean/lake absent.

## 1. Exact target

For K=log_P N in [5/3,1.68], u=log_P Q, t=log_P R, s=u+t, w=K-s, assume u>=.5, u<=t, s in [1.291,1.414], t>=.6801. With full fixed-multiple prime dyads q in [Q,2Q], r in [R,2R], define

    J= sum_(q,r) # {ell prime: 3<=ell<=P, qr divides N-ell},
    H=(P/log P) (sum_q 1/q)(sum_r 1/r).

For every fixed A and uniformly in N,Q,R in this region, the proposed local estimate is

    J <= (20000/1599+o(1)) H + O_A(P/log^A P).                  (JZ-MIX)

Actually the proof works on widened exponent bounds u,t>=.4999, t>=.68005, s in [1.2909,1.4141], without the ordering u<=t. These imply max(u,t)<=.9142. Smoothing BOTH full prime dyads by nonnegative smooth U,V each =1 on [1,2], supported in [1-eta,2+eta] and bounded by 1 is essential; their weights log(q)/log Q and log(r)/log R are >=1 on the original dyads. Ordered q<r may be bounded above by all pairs including the diagonal, with qr divisibility still used. The enlargement covers the weak-limit boundary t=.6801 and the other closed boundaries. It permits full-dyad coverings of rectangles with arbitrarily small fixed neighborhoods and summation of additive errors. By reciprocal-prime PNT sums and portmanteau on open neighborhoods, the limiting measure is dominated on this strip by density (20000/1599)/(ut) in (u,t), equivalently (20000/1599)/[u(s-u)] in (u,s). Full prime dyads only, not arbitrary q/r subsets. The asymptotic may depend on smoothing and fixed A.

## 2. Bibliographic input and hypotheses

- Montgomery–Vaughan, Multiplicative Number Theory III, Chapter 28, Theorems 28.1 and 28.3, (28.9)–(28.12), Corollaries 28.2 and 28.4 (pp.200ff), primary source author's chapter slides [Chapter 28](https://personal.science.psu.edu/rcv4/597-5f25/Class597-28.pdf), original volume [Vol3](https://personal.science.psu.edu/rcv4/Vol3/Vol3.pdf). Theorem 28.3/Cor 28.4 explicitly cover N_2(sigma,F,T)=sum_(f<=F) sum_(chi mod f)^* N(sigma,chi,T), counting zeros with beta>=sigma, |gamma|<=T, with multiplicity. Uniform F,T>=1 and 1/2<=sigma<=1, bound N_2 << (F²T)^((12/5)(1-sigma)) log^C(2FT). For 2/3<=sigma<=1 and eta>0, (28.12) gives log^C(eta)(2FT) times [(FT)^((2+eta)(1-sigma))+(F²T)^(3(1-sigma)/(3sigma-1))]. In particular take eta=1/10 to replace 12/5 by 15/7 on sigma>=.8. Both statements retain pure logarithmic losses, critical near 1. The source author's chapter statement checked; no dependence on the unreviewed 7/3 preprint.
- Khale arXiv:2210.06457, Theorem 1.1 and equation (3.3) pp.4–5, [primary PDF](https://arxiv.org/pdf/2210.06457): high-height zero-free width c/[log f+(log |gamma|)^(2/3)(log log |gamma|)^(1/3)] for primitive nonprincipal characters (precise fixed absolute constants immaterial). For f=1 use zeta VK region, MV III Thm24.18, (28.34). Only f<=2 log^M P and |gamma| in [P^.1/2,2P^.68001] needed, lower expression means (P^.1)/2. Thus width delta >>_M (log P)^(-2/3)(log log P)^(-1/3), no real Siegel zero retained.
- Same hybrid LS as inherited: sum_(f<=F)sum_chi^* integral_|tau|<=T |sum b_n chi(n)n^(-i tau)|² << (L+F²T) sum |b_n|² for positive fixed-multiple support n~L, derived in parent from multiplicative LS and short logarithmic interval Plancherel. Ordinary divisor moment bound sum_(n<=Y) d_k(n)^2 <<_k Y(log(2Y))^(k²-1) follows from d_k(n)^2<=d_(k²)(n) (prime-power counts via nonnegative k-by-k matrices with prescribed marginals; every two compositions have at least one such matrix) and repeated harmonic summation. No external result on dispersion of primes with moving N is assumed.

## 3. Reduction and conductor split

Use the inherited one-root Selberg square (level P^(lambda/2), lambda=.1599), smoothing ell and v, majorizing primes by a positive square and using prime dyad weights just specified. At squarefree d<=P^lambda put e=(d,N), b=d/e. Character expansion modulo b after v=e z and inducing primitive f|b; remove unit restriction using z=c n where c|b/f. Let a=log_P F for conductor dyad f~F, x=log_P(ec), Z=P^z with z=w-x; a+x<=lambda. After Mellin inversion, the factors are

    A(tau)=1/(Q log Q) sum_q log(q) U(q/Q) chi(q) q^(-i tau),
    B(tau)=1/(R log R) sum_r log(r) V(r/R) chi(r) r^(-i tau),
    C(tau)=1/Z sum_n W(n/Z) chi(n)n^(-i tau),

where q,r prime; W fixed smooth on a compact positive interval. SAME primitive character and same Mellin sign are essential, given by multiplicativity in q r n, not an arbitrary bilinear model. Principal f=1 means C replaced by C-C_cont where C_cont is the corresponding continuous integral; its rapid high-t decay and small-t discrepancy are treated separately. Mellin factor bounded by O_j((P/N)(1+P|tau|/N)^(-j)), allowing truncation theta=log_P T<=K-1+.00001, hence theta<=.68001. The normalized sieve error is controlled by dyadic blocks with outer factor P^(-a-x+o(1)) multiplying sum_(f~F)sum_chi^* integral |ABC|. More precisely, for logarithmic savings in the small corner, write

    (log P)^C sum_(e|N) d(e)^J/e sum_c d(c)^J/c²
       sum_F (max_(f~F) d(f)^J)/F * sum_(f~F)sum_chi^* integral |ABC|.

Reason: summing 1/phi(b) of multiples b of fc with d(eb)^J weight contributes <=d(e)^Jd(c)^Jd(f)^J log^C P/(fc), with additional cofactor rescale 1/(ec). e,c sums cost polylog, d(f)^J/F <= const_J F^(-1/2). Fixed J; all dyads logarithmic. Main for f=1 is exactly continuous density because phi(b)^(-1) sum_(c|b) mu(c)/c=1/b. No prime-power substitution into this arithmetic square. Full details of congruence, Mellin scaling, and Selberg optimizer inherited from above.

If a+x>=.001, the inherited mixed LS for AC and B applies to the now smooth and bounded prime weights: relative exponent

    E_mix=max(-a-x,(theta-t)/2-x,(theta-(K-t))/2-x/2,
              theta-K/2+a-x/2).

With widened rectangle, these four branches <=-.001,-.00002,-.042895,-.00009, respectively. Last uses lambda=.1599 and K<=1.68. Therefore this range has uniform power saving; principal removed continuous C treated as before (small |tau| AB energy bounded, high |tau| rapid decay). This requires t>.68001, but no further density input.

Assume henceforth a+x<.001 (constant-factor dyad endpoints harmless). Then

    z>=5/3-1.4141-.001=.251566...,
    D=theta+2a<=.68201=:D0.

For |tau|<=P^.1 and all f in this corner, periodic/Euler summation bounds C (or principal discrepancy) by O(f(1+|tau|)/Z)=O(P^(-.1505)). The summed AB mean by LS and Cauchy is O(1) since .102<min(u,t). This gives power saving. For high |tau| we prove the new estimate across the entire small-conductor corner, not merely conductors below a power of log.

## 4. New high-frequency lemma: product of two zero sums with one common kernel

Let L=log P, T0=P^.68001. First replace the prime sums A,B with A*,B* obtained using Lambda(n) on all integers instead of log q/log r on primes (same log-normalization). Their differences have coefficients supported on proper prime powers, bounded by O(1/Q) or O(1/R). At most O(Q^(1/2) log Q) such powers; the normalized coefficient energy of A*-A is O(Q^(-3/2) log P), and similarly R. Hybrid LS bounds the summed L² errors on all f~F and |tau|<=T0 by O(log^C P * P^(-.06784)) since 1.5*.4999-.68201=.06784 and .4999/2>.06784. Products BC and A*C have coefficients bounded before normalization by O(d_2(n)), hence energies O(log^C P/(RZ)) and O(log^C P/(QZ)). Both support exponents at least 5/3-.9142-.001=.751466...>D0. Their summed L² norms are O(log^C P). Cauchy on (chi,tau) therefore gives a power-saving error in the L1 integral of ABC relative to A*B*C via

    ABC-A*B*C=(A-A*)BC + A*(B-B*)C.

This is why a naive uniform O(Q^(-1/2)) approximation multiplied by T0 (or even only sqrt(T0)) is not adequate here. No arithmetic incidence replaced by prime powers.

Use Mellin explicit formula separately for A* and B*. Shift from Re(v)=2 to Re(v+i tau)=-1/2; the residue of principal pole at v=1-i tau decays rapidly by smooth Mellin transforms, trivial zero plus vertical contour contribute O(Q^(-1)log^C P) or O(R^(-1)log^C P); contour bound from functional equation plus absolute convergence on Re(1-v-i tau)=3/2. These latter errors have a uniform pointwise bound; when multiplied by the other polynomial and C their aggregate integrals are power-saving by Cauchy as above: the total measure of f~F, |tau|<=T0 is O(P^D0), and BC or A*C L² norm O(log^C P), so O(P^(-u +D0/2)) and analogously R. Expanding both zero sums introduces only these errors (or their product, also vanishing), because either A* or B* can be retained in telescoping and their *cofactor product* L² estimate already proved; a zero sum equals its polynomial plus pointwise error. The principal continuous C term at high t is rapidly decaying and integrated against trivial bounded prime polynomials. All signs and primitive conductors match.

Truncate nontrivial zeros to (P^.1)/2 <= |gamma| <= 2T0. Omitted zeros are arbitrarily small by smooth rapid Mellin decay and standard unit-interval zero count O(log(f(|gamma|+2))); the lower height exclusion is needed for the zero-free estimate on small f. Now both zero expansions (absorb log normalizations and U,V constants) satisfy

    |A*_zero(tau)| << sum_rho w_rho(tau) P^(-u(1-beta)),
    |B*_zero(tau)| << sum_rho w_rho(tau) P^(-t(1-beta)),
    w_rho=(1+|gamma-tau|)^(-2).

The weights are identical because the primitive L-function and tau sign coincide; the different smooth Mellin transforms are individually dominated by that common kernel. The sum of weights is O(log P) from unit-interval zero count. For any nonnegative weights w_j and two monotone functions of the same variable beta, weighted Chebyshev covariance gives

    (sum_j w_j X_j)(sum_j w_j Y_j)
       <=(sum_j w_j)(sum_j w_j X_jY_j).

Proof: difference RHS-LHS = (1/2)sum_(i,j) w_i w_j (X_i-X_j)(Y_i-Y_j)>=0. Here X_j=P^(-u(1-beta_j)), Y_j=P^(-t(1-beta_j)), both increasing in beta. Thus

    |A*_zero B*_zero| << log P sum_rho w_rho P^(-s(1-beta)).

This combines u+t before the density estimate, rather than demanding a second moment of either individual prime polynomial in a range where it fails.

## 5. Joint C moments and aggregate density with exact margins

For a stratum of zeros with real parts beta in [sigma,sigma+1/log P], set W_sigma(chi,tau)=sum_rho in stratum w_rho(tau), with n_sigma its total zero count across f~F and primitive chi. Then sup W_sigma<<log P and sum_(f,chi) integral W_sigma <=const*n_sigma. By Hölder, for each k=2 or 3,

    sum_(f,chi) integral W_sigma |C|
        << log^C P * n_sigma^(1-1/(2k))* (1+P^D/Z^k)^(1/(2k)).

Indeed C^k is a polynomial of length O_k(Z^k) and coefficient energy O(log^C P/Z^k) by the divisor moment bound above; apply hybrid LS. O(log P) beta strata suffice (clip at .5,.8); weight P^(-s(1-beta)) changes by at most exp(s) inside a stratum. For beta<=.5 combine as a single stratum using weight <=P^(-s/2), n<=P^D log P which is no larger than the Cor 28.4 bound at sigma=.5. With h=1-sigma and density exponent d(σ) (12/5 everywhere, or 15/7 for sigma>=.8), the resulting exponent prior to outer F^-1 is at most

    E_k = h [(1-1/(2k)) d(σ) D0 - s] + (D0 - k z)_+/(2k).

All ranges checked exactly by companion rational script.
- For s>=1.365 choose k=3, all h. Since 3z-D0>=.07269 and s-2D0>=.00098, E3<=-.00098 h.
- For s<=1.365 and sigma>=.8 choose k=3. With d=15/7, s-(25/14)D0>=.073025; still no additive term.
- For s<=1.365 and sigma<=.8 choose k=2. The coefficient (3/4)(12/5)D0-s=1.227618-s<0. As h>=.2, E2<=.2(1.227618-s)+(D0-2(5/3-s-.001))_+/4. On the branch where positive part is zero, this is <=-.0126564. On the other branch the expression is increasing in s with slope .3; at s=1.365 it is <=-.0073072333. Thus E2 has fixed negative margin.

Therefore after summing strata and all high frequencies, the unconditional coarse bound sum_(f,chi) integral |ABC|<<log^C P holds on every small-(a+x) conductor dyad, even zeros arbitrarily near 1 (power-saving error terms included). For F>=log^M P, the outer conductor factor F^-1 max d(f)^J <=const_J F^-1/2 absorbs that and all inherited fixed log losses, choose M sufficiently large depending on A. This does NOT use VK in large conductors.

For F<=log^M P, the retained high-height zeros obey the VK width delta >>_M (log P)^(-2/3)(log log P)^(-1/3), so in the k=3 branches P^(-.00098 h) or P^(-.073025 h) is <= exp[-c_M (log P)^(1/3)/(log log P)^(1/3)], faster than every inverse log power. The k=2 branches have fixed power saving. Cor28.4 applies uniformly near 1 with log loss; no fixed additive epsilon in its exponent. Thus for F<=log^M P the high-frequency contribution is O_A(log^(-A) P) for every fixed A, also after summing the logarithmic blocks and all outer factors. This completes the new analytic part of the local proposed cap.

## 6. Selberg constant, numerical checks, remaining lock

With all conductor ranges controlled and the inherited squarefree/Mellin reduction, the divisor-weighted remainder is O_A(P/log^A P) for every fixed A. The inherited Selberg square at D_s=P^(lambda/2) has main density 1/G(D_s), G(D_s)=sum_(d<D_s) mu²(d)/phi(d)=log D_s+O(1), weights bounded by one; expanded LCM coefficients <=tau(d)^2. Small prime ell<D_s contribute O(D_s) since N-ell has at most 3 distinct prime factors >P^.4999 up to the fixed-multiple smoothing edges. This gives sieve constant 2/lambda=20000/1599=12.5078..., with main H times smoothing loss tending to 1 by ordinary prime number theorem; let fixed smoothing thickness tend to zero only after P tends to infinity. Hence JZ-MIX as stated, subject to inherited reduction audit. The enlarged threshold .68005 has strict .00002 margin in E_mix, so there is no assumption of zero weak mass at t=.6801.

Check script uses only exact fractions, all thirteen positive margins verified; it verifies inequalities, not analytic number theory. Lean/lake unavailable; no claim formal proof. The approach is new relative to the single-prime high-t density lemma (threshold .818) of 08aa9064 and differs from previously refuted monomial hybrid LS because it combines zeros of the SAME L-function before inserting a cofactor moment. A remaining analytic lock: t<=.68001 at moderate/large a+x with x small; E_mix second branch becomes nonnegative. New regional BV/deficit arithmetic may avoid needing a pointwise cap there; that transfer belongs to the coordinator's separate geometry lane and is not presumed here. No global cap31 or conditional Hall relaxation assumed or proved. Hughes reflection obstruction and Omega remain unchanged.
