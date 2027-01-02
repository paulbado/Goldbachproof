# Mur II — double large sieve for the low-low deficit, even on moving progressions

- PI Idriss Olivier Bado; harmonic/polymath specialist; date 1 Jan 2027 01 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, #121 head 41edfc735792fe93b0ff159d1f94881b38ae5451, sprint 114230bf699d38e3ea63e42d0e23f44ddec60c85. Read issue #1 through 8268868213, latest Claude audits #174/#175 (which predate this). Continuation of arith24 commit d4c229ede84b18bdc65b4dd8749ada171ba3ac68.
- Status: **proved unconditional exceptional-height / moving-progression estimate** for the actual low-low statistic X. Application to narrow saturation is conditional on Proposition F and same six defects as arith24. No pointwise closure, no AP theorem at the large denominator or a new distribution theorem for primes in AP. Independent of GM short-interval theorem.
- References: Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134 DOI 10.1112/S0025579300004708, [Theorem 1 (1.4) p119 and §2 Lemma 1 p122](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), explicitly reopened primary paper for primal and dual forms. R. C. Vaughan, [The Bombieri–Vinogradov theorem, §1 pp1,3](https://personal.science.psu.edu/rcv4/Bombieri.pdf), maximal reduced-residue estimate and partial summation (4), classical BV only for prime moduli < P^(.5−eta); BT (same MV paper Thm 2, p120), weighted Mertens/PNT. This is a double application of the same additive large sieve; no unverified extension.

## 1. Statement, quantitative gain and correction

Let P prime tending to infinity, L=log P, m=π(P)−1, odd prime labels ℓ≤P. For even N write t_p=log_P p and the actual low-low weighted statistic
    X(N)=m^(−1) ∑_(ell odd prime<=P) ∑_(p<r<=sqrt P, pr>sqrt P, pr|N−ell) t_p t_r.
For any fixed c<1/16 with c≥0, put beta_*(c)=1−sqrt(1/4−4c). Fix any beta∈(max(.5,beta_*(c)),1], A,B>0 and integers H≥1, h with 1≤h≤P^A, and M arbitrary. The number of EVEN heights N=M+h k, 1≤k≤H, |N|≤P^B, with X(N)≤c is
    ≪_(beta,c,A,B) (H L² + P^(2 beta) L)/P.                       (1)
Uniform in M,h,H, and holds for sufficiently large P in terms of the fixed parameters. Require 1≤|N|≤P^B (N=0 is excluded); the application stays in the positive Goldbach range. The assertion is unconditional; only the application to saturation uses F.

For c=.04911 in arith24 take exact beta=.77, beta_*=1−sqrt(1339/25000)=.7685696649... . Then (1) is O(H L²/P + P^.54 L). One can replace .54 by any fixed exponent >.5371393298... and <1 by taking beta closer to beta_*. This is optimal in this substrip/positive-mass transfer at the level of the upper-modulus exponent (not a claim of optimal large sieve or true exception count). The unconditional baseline for beta=.77 is 1971/40000=.049275, margin 33/200000=.000165 over c. Use delta=.00008.

For N in a dyadic K∈[5/3,1.6687] block, H~P^K and h=1, conditional narrow saturation heights satisfy X(N)<.04911 eventually by arith24 and hence belong to a deterministic exceptional set of O(P^(K−1)L²) heights. At K=5/3 the bound is O(P^(2/3)L²). In arith24 §5 the proven earlier estimate O(H/sqrt P + P) gives O(P^(7/6)) (NOT O(P), which was a subsequent arithmetic typo). Even without truncation beta=1 the double large sieve improves the earlier estimate to O(H L²/P+P L). The truncation is important: it improves P to P^.54 in the second term.

The estimate is stronger along progressions. In any dyadic block N∈[X0,2X0] with X0≈P^K and K≥5/3 fixed within the polynomial height range, any modulus h≤P^(169/150−eta), eta>0 fixed, and any residue, the proportion of even heights with X(N)≤.04911 is O_eta(L²/P+P^(−eta)L), since the number of steps H≈X0/h≥P^(.54+eta). For odd h use step 2h to retain even heights, changing only constants. Residues with no even heights are vacuous. Here 169/150=5/3−.54=1.126666...; for beta close to beta_* the exponent approaches 5/3−(2beta_*−1)=1.1295273... . This is uniform along polynomial-size modulus/residue families, not merely an ordinary interval statement. No assertion that a counterexample must lie in a particular progression, or that all such exceptions disappear. The finite large-sieve inequalities (3)–(5) have explicit constants, but the BV/Mertens steps here do not supply an effective numerical threshold for the margin; this is not a finite-range closure.

## 2. Nonnegative truncation with a coprimality cut

Set Q=P^beta. Let Dcal consist of d=pr, distinct odd primes p<r≤sqrt P, sqrt P<d≤Q, with gcd(d,h)=1. Unique prime factorization means one unordered pair per d. Put
    X_h,beta(N)= ∑_(d in Dcal) w_d A_d(N), w_d=t_p t_r, A_d(N)=m^(−1)#{ell odd prime≤P:ell≡N mod d}.
All weights nonnegative, and A_d≥0, so X(N)≥X_h,beta(N). The odd pair restriction does not exclude any actual contribution at even N (N−ell odd), but nonnegative dominance suffices regardless. Define
    C_h,beta=∑_(d in Dcal) w_d/d.
Then uniformly for h≤P^A,
    C_h,beta = C_beta+o_A(1), C_beta=1/16−(1−beta)^2/4.       (2)
Proof: the weighted prime measure ν_P=Σ_(odd p<=sqrt P) (t_p/p) δ_(t_p) converges weakly to Lebesgue measure on [0,.5] by weighted Mertens. Its product converges as well on the bounded square (e.g. approximate via finite rectangular partitions). Boundaries of the region .5<t+u≤beta have measure zero, and the same-prime diagonal has weight ≤L^(-2)Σ_p (log p)^2/p²=o(1). Half the area is .0625−(1−beta)^2/4. Omitting p|h has loss at most O(Σ_(p|h,p≤sqrt P) t_p/p), since the other marginal has bounded mass. For p≤L², weighted Mertens bounds that sum by O(log L/L); for p>L², use Σ_(p|h) log p≤log h≤A L to bound by A/L². Uniformity of (2) follows.

More generally, restricting alpha<log_P d≤beta where .5≤alpha<beta≤1 gives C_{alpha,beta}=((1−alpha)^2−(1−beta)^2)/4. At fixed beta the largest possible baseline occurs alpha=.5, and C_beta>c is needed to obtain a strictly positive margin by X≥subset alone. This proves the optimal beta threshold within these restrictions. In contrast to the old single-dual-LS variance, raising alpha no longer improves the exponent in the H term, so it is not useful here.

## 3. Primitive Fourier decomposition, uniform lower modes

Set e(x)=exp(2πix), S(x)=m^(−1)Σ_(ell odd prime≤P)e(−ell x). CRT yields for d=pr
    A_d(N)=1/d +(A_p(N)−1/p)/r +(A_r(N)−1/r)/p
                       + (1/d) Σ_(a mod d, gcd(a,d)=1) S(a/d)e(aN/d).
Summing gives X_h,beta=C_h,beta+E_h,beta+Z_h,beta, where
    E_h,beta(N)=Σ_p B_p(A_p(N)−1/p), B_p=Σ_(r eligible) t_p t_r/r
    Z_h,beta(N)=Σ_(d in Dcal) Σ_(a mod d, gcd(a,d)=1) b_(d,a)e(aN/d),
    b_(d,a)=(w_d/d)S(a/d).
Here p runs over odd primes ≤sqrt P, and eligible r means the unordered pair satisfies Dcal. Since 0≤B_p≲t_p uniformly in all h,beta, the proof of arith24 extends uniformly to E_h,beta=o(1), as follows. Fix eta>0. For p∤N with p≤P^(.5−eta), ordinary BV using maximal reduced residues bounds the sum of absolute π errors by O_eta,B(P L^(-B)) for any fixed B (choose a sufficiently large log power in standard BV, see Vaughan §1). Divide by m~P/L; π normalized by m instead of π(P) differs by a negligible term, and excluding label 2 incurs at most 1 per p, aggregate O(π(sqrt P)/m)=o(1). Replacement of 1/(p−1) by 1/p costs O(L^(−1)Σ_p log p/[p(p−1)])=o(1). For P^(.5−eta)<p≤sqrt P and p∤N use BT, giving A_p≪1/p uniformly, hence the cost O(eta+o(1)) by weighted Mertens. For p|N, A_p=1/m at most and omitted reciprocal mass Σ_(p|N,p≤sqrt P) t_p/p is o(1) uniformly when |N|≤P^B for fixed B (same split at L² as for h). Thus E=o(1) for nonzero polynomial heights N. For arbitrary N without a size bound this last reciprocal mass need not be small, explaining the polynomial height restriction in (1). More generally the same conclusion holds with the individual reciprocal mass o(1). No AP estimate for modulus pr used anywhere in E.

Combining (2), E=o(1), and X_h,beta≤X, any eligible height with X(N)≤c has
    Z_h,beta(N) ≤ c−C_beta+o(1) < −delta
for any fixed 0<delta<C_beta−c and sufficiently large P. Z real because S(−a/d)=conj S(a/d) and primitive fractions occur in conjugate pairs. Absolute value would suffice. For beta=.77 and c=.04911 choose delta=.00008.

## 4. Double additive large sieve — exact energy bound

Let d run over a dyadic bin D≤d<2D with D≥sqrt P, truncating at Q and discarding gcd(d,h)>1 as above. All reduced fractions a/d in this bin are distinct modulo 1, circular spacing ≥1/(4D²) by the integer numerator in the difference. The primal form of MV (1.4) with the sequence on 1≤n≤P equal to m^(−1)1_(n odd prime) yields
    Σ_(d,a primitive in bin) |S(a/d)|² ≤ (P+4D²)/m ≤5D²/m.
No normalizing φ-factor occurs: these are additive fractions, not multiplicative characters. The coefficient norm² on the primes is exactly 1/m. Since 0≤t_p,t_r≤.5, |w_d/d|≤1/(4D), and hence
    Σ_(d,a in bin) |b_(d,a)|² ≤5/(16m).                       (3)
This primal bound replaces the older separate residue-occupancy estimate O(1/D) per bin by O(log P/P), a power saving whenever D<<P/log P.

Now use the dual form. On the progression N=M+h k, write Z=Σ b_(d,a)e(aM/d) e(k h a/d). As gcd(h,d)=1, the transformed fractions h a/d modulo 1 retain reduced denominator d and remain distinct: within the same d multiplication by h is injective, and distinct reduced denominators cannot coincide. Thus the same Farey spacing estimates apply independently of h and M. For ALL the included fractions d≤Q, spacing at least 1/Q². Put D_j=2^j sqrt P, j≥0 with D_j≤Q, and J=# these dyads≤1+log_2(Q/sqrt P). Partition with lower cutoff d>sqrt P. By MV dual and (3),
    Σ_(k=1)^H |Z(M+h k)|² ≤ (H+Q²) 5J/(16m).                (4)
We may include odd or large N in this variance sum even when the interpretation E=o(1) is restricted to polynomial even N; no polynomial assumption is needed for (3) or (4).

Improve the second term by splitting dyads at 2D_j≤sqrt H. Treat all these lower dyads as one set (spacing ≥1/H), so its squared norm≤2H*5J/(16m). Each remaining dyad has H<4D_j²; its squared norm≤(H+4D_j²)5/(16m)≤(5/2)D_j²/m. Summing its norms by triangle inequality costs ≤sqrt(5/(2m)) Σ_j D_j ≤2Q sqrt(5/(2m)) on these remaining dyads. Squaring the two combined norms using (a+b)²≤2a²+2b² gives the second finite bound
    Σ_(k=1)^H |Z(M+h k)|² ≤ 5 H J/(4m) +20Q²/m.              (5)
This uses the same coefficients once in each partition; no overlap. The constants are intentionally loose. Either (4) or (5) can be used; with m~P/L, J≪L, (5) gives O((H L²+Q² L)/P). For each X(N)≤c in the polynomial even range there is |Z|≥delta, so divide (5) by delta² to prove (1), with 1≤|N|≤P^B explicitly included. This is a large-sieve upper count, not an exclusion at every height.

## 5. Scope, first unsupported estimate and tests

The arithmetic identity, truncation, and double large sieve are unconditional for the actual primes. The conditional interface on saturation uses precisely arith24's Proposition F and b<=.31; there is no use of hypotheses on high tuples in the variance estimate. This improves previous density/variance results by a power of P, and the progression version gives uniform control even for a modulus larger than P (as long as there are enough steps). It does not control isolated heights or an N-dependent fake label set: the same label set of all prime ℓ≤P is used simultaneously at every height. It cannot force Ω or Wall II pointwise.

First remaining lock: eliminate the remaining O(P^(K−1)L²) exceptional heights, or use further arithmetic necessary constraints incompatible with both exceptions. No general prime-in-large-AP lower bound is inferred. No reruns/API calls, main untouched, Lean/lake unavailable. Companion checker verifies exact Ramanujan identities, rational coefficient norms and the primal+dual finite bounds on small genuine prime-label samples with rational weights, also checks distinct transformed fractions and progression identities. These numerical checks are algebra diagnostics, not asymptotic evidence.

Actual checker output (Python exact rational arithmetic, no numerical tolerance): P=101, 257, 1009, 2003, 4001 and multiple h; all exact checks pass: 24 direct-energy, 549 Ramanujan-energy, 65 primal-bin, 101132 primitive fractions, 2244 direct CRT, 10160 progression CRT, 102 dual-bound checks. Baseline 1971/40000, margin 33/200000, beta_* bracket (9607/12500,38429/50000). See companion script for exact tested sample parameters.
