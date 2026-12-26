# Mur II: label-semiprime subtraction barrier, and a two/three-prime composite correction at the critical height

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / middle moduli, actual-height signed correction
- **Status:** exact scalar obstruction and unconditional mean calculation; proposed sufficient pointwise criterion conditional on the signed dispersion inputs of FA/F. The new required pointwise composite lower bound is OPEN. No Goldbach or Wall II closure.
- **Assumptions:** ordinary PNT/Mertens, additive large sieve, classical upper linear-sieve function F(s), and the stated factorable signed remainder estimates from FA/F (only for the conditional sufficient criterion). The obstruction grants the hypothesized levels and deliberately grants exact subtraction of all rough semiprime labels.
- **Dependencies:** [FA #31](https://github.com/paulbado/Goldbachproof/pull/31), [audit #33](https://github.com/paulbado/Goldbachproof/pull/33), [F v3 on base](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md), [Theorem S on base](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md), [distribution-profile.md §2](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md). We use Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), Th. 1, pp. 308–309, as transcribed/audited in F and #31, with 2<=z<=sqrt(D). For the delay functions see [Kevin Ford, Linear sieve, §VII](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=1) and [Terence Tao, linear sieve notes](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). We checked the existing Theorem S and the FA/F synthesis before this calculation; neither of their top or middle prime upper bounds is claimed new. AP2/AP3 concerns prime factors of N−ell on prime rows; the correction below instead counts composite **labels ell themselves**, which are not those rows.

## Statement

Take P growing through primes, L=log P and N even. Write K=log N/L. In the actual critical band 5/3<=K<=1667/1000 take

    lambda0(t) = max((14-1667/1000-10t)/14, 1-(1667/1000)/6-t/2)
    lambda(t) = lambda0(t)-1/2000,
    u(t)=2 lambda(t)/7,     tau=1/100000.

Partition into dyads (Q,2Q] with t=log_P Q. Retain full dyads inside [P^(.5+tau),P^(1-tau)]. On each such dyad, C_j(Q,N) is the sum of log q over prime q in the dyad and odd integers 3<=ell<=P such that

    q | N−ell,     Omega(ell)=j,     least prime factor of ell > P^u(t),

where Omega counts with multiplicity; j=2,3. Let C(N)=sum of C_2+C_3 on the retained dyads.

**Conditional sufficient criterion.** Assuming the uniform bounded-coefficient bilinear remainder estimates used in the derivations of FA/F (not merely their final prime-count inequalities), one has, uniformly in all N in the stated band,

    Sigma_large(N) := sum_{sqrt P<q<=P prime} log(q)n_N(q)
                     <= 3.099 P − C(N) + o(P).                 (1)

It suffices to prove C(N)>=1.94 P on every hypothetical BadFamily in this band (or every N to get Ω). Indeed (1) would give Sigma_large <=(1.159+o(1))P<7P/6. Conversely, on a putative BadFamily the existing low-prime mass formula forces C(N)<=(3.099−7/6+o(1))P=(1.932334+o(1))P. This is a joint deficit of the incidences of rough composite LABELS, rather than a factor-size law of the prime rows. A proof of the new lower bound is not supplied.

**Unconditional benchmark.** For all but o(X) even N in any block [X,2X] inside the band,

    C(N) >= (1.962-o(1)) P.                                     (2)

The mean coefficient is numerically about 1.974 before the tiny endpoint deletion; the displayed 1.962 is a certified lower bound. Thus 1.94 is strictly below the actual generic composite correction, not an arbitrary oversized target. (2) cannot remove a single deterministic exception.

**Barrier to using only label semiprimes.** Even granting level 1/2 in all middle dyads, a linear-sieve upper bound minus the EXACT semiprime label contribution cannot give the needed uniform cost below 7/6 by this scheme, when cutoffs are in a fixed compact subset of (0,1/2]. The optimistic residual main term is >=1.1735 P at typical heights, and >=1.1679 P even with constant level .502. Also grant the larger level .525 on [.5,.535] and .5 elsewhere: the floor is >=(.07*1.106+.93*1.1735)P>7P/6. These are obstructions to the specified main-term bound and correction, not lower bounds on the actual Sigma_large or impossibility of other sieves.

## Proof or derivation

### 1. Correct the sifted multiset, with a cutoff smaller than in FA/F

In a dyad the dual multiset consists of odd labels ell ≡ N modulo prime q∼Q, with log q weights. Let Xcal=(P/2) sum_{q in dyad}log(q)/q; on compact t intervals this is (P/2)(log 2+o(1)). For each odd squarefree modulus d all of whose factors are below z=P^u(t), the main density is 1/d (since q>z). The FA/F proofs bound the signed bilinear remainder at their proposed factorable splits for arbitrary bounded separated coefficients on the joint support rs|Pi(z). The estimates use level D=P^lambda and factor split sizes, not a required LOWER bound on z. Therefore grant their signed estimates on the smaller support z=D^(2/7), which is allowed by z<=sqrt(D). The profile switches at t=4Kmax/9>Kmax/3, so only the first F branch is used; the FA branch covers the lower range. The fixed 1/2000 slack and compact t restriction avoid endpoint/diagonal losses. This deduction is conditional on those underlying analytic proposals, not on a pointwise prime count alone. Any restrictions of the analytic proofs specifically to z=sqrt(D) would have to be rechecked; none appears in the bounded-coefficient estimate as stated.

The upper linear sieve has main coefficient Xcal V(z)F(s), s=log D/log z. Here V(z)=(2 e^(-gamma)+o(1))/(u L) because the odd prime sieve omits 2. Thus normalized by P log 2/L, the main coefficient at s=7/2 is e^(-gamma)F(7/2)/u. The classical formula for 3<=s<=4 is

    e^(-gamma) s F(s) = 2(1 + integral_0^(s-3) log(1+x)/(2+x) dx).

It follows directly from (sF(s))'=f(s−1) and f(v)=2e^gamma log(v−1)/v for 2<=v<=4. Use the smooth majorant and layer-cake as in F §A. Choose its excess integral and the factorable-sieve epsilon arbitrarily small after fixing the slack; take limits. The omitted q dividing N number O(1) in this range; their complete odd-label weights in a compact dyad are O(P L/Q), negligible globally. Small PRIME labels ell<=z contribute at most O(P^(.16)L)=o(P), since each ell has at most a bounded number of factors q>sqrt P in N−ell.

For each q, the sifted odd labels partition disjointly into 1 (if included), primes >z, composite labels with Omega=2, with Omega=3, and with Omega>=4. Dropping the last and possible 1, then subtracting the two indicated actual composite contributions, bounds the prime incidences above z. This is an exact inequality for every N before using any asymptotic upper bound. Restoring the small prime labels proves

    prime incidence on retained dyads
       <= [integral_.5^1 2(1+A)/lambda(t) dt + o(1)] P − C(N),
    A=integral_0^.5 log(1+x)/(2+x) dx.

The integral deliberately extends the positive sieve main term over the tiny omitted intervals. These intervals themselves are covered by the existing Brun–Titchmarsh bound at the bottom (cost <=2 log(.5/(.5−tau))) and Theorem S at the top (cost <=8 tau/[(2−Kmax)(2−Kmax−tau)]). Partial end dyads can be included in a strip widened by O(1/L); their added cost is o(1). This is why the endpoint deletion does not surreptitiously discard prime mass.

The companion uses log(1+x)<=x−x²/2+x³/3 and (2+x)^(-1)<=1/2−x/4+x²/8 on [0,.5] (all factors nonnegative), integrates the polynomial product exactly, then uses the exact affine integrals for the two profile branches. Their crossing is c=4Kmax/9:

    integral_.5^1 2/lambda(t) dt =
      (14/5) log(lambda(.5)/lambda(c)) + 4 log(lambda(c)/lambda(1)).

Rational upper certificate: sieve main coefficient <3.097464; bottom+top allowance <.000762, total <3.098226<3.099. This proves (1) and the claimed necessary deficit under BadFamily using Lemma T/E and the corresponding low-prime upper bound on the base repository. In particular there is no inference from average to uniform.

### 2. Actual rough semiprime and triple benchmarks, not an independent model of the factors

Fix u in a compact subinterval of (0,1/3). Define B_j(u;P) as the set of odd integers ell<=P with Omega(ell)=j and every prime factor >P^u. Uniformly on such compact sets, PNT gives

    #B2 = (P/L)(b2(u)+o(1)),   b2(u)=log((1-u)/u),
    #B3 = (P/L)(b3(u)+o(1)),
    b3(u)=(1/3) integral_u^(1-2u) log((1-t-u)/u)/(t(1-t)) dt.

For clarity, count ordered prime tuples. Ignore repeated primes at cost O(P^(1-u)) possible ell (sum over squared divisors), times a bounded ordering factor. For triples sum over p,r>P^u with pr<=P^(1-u); by uniform PNT the count of the third prime is P/[pr log(P/(pr))] plus the lower-endpoint subtraction pi(P^u) and uniform relative o(1) error. The subtraction totals O(P/L²), since the count of ordered p,r with pr<=P^(1-u) is O(P^(1-u)/L) by first summing p reciprocals and bounding the number of r≥P^u by PNT. Divide by 6 for each triple. Mertens/PNT partial summation gives the integral over t,v>=u, t+v<=1-u with integrand 1/[6tv(1-t-v)]. Integrate in v to get b3. For pairs the analogous integral is (1/2) integral_u^(1-u) dt/[t(1-t)]=b2. Uniformity follows by partitioning the compact exponent simplex into fixed boxes, then refining, using bounded integrands and O(mesh) boundary-strip volumes. This handles variable cutoffs on the fixed dyadic profile. In particular no claim about the factor distribution of N−ell is made.

For any odd-label set B of size m=O(P/L), independent of N, the q-weighted incidences in a dyad form a finite Fourier series in N=2n. Its constant term is m * w_Q where w_Q=sum_{q in dyad}log(q)/q. The nonzero coefficient squared norm is O(P²/Q), uniformly: by orthogonality

    sum_{a mod q} |sum_{ell in B} e(-a ell/q)|²
      <= q m (1+P/q),

and the coefficient weight is log(q)/q. Summing over O(Q/L) primes yields the asserted bound for sqrt P<=Q<=P. The frequencies 2a/q (q odd prime, 1<=a<q) are distinct and separated modulo 1 by at least 1/(4Q²). The dual additive large sieve on a block of ≍X consecutive even heights bounds the mean squared deviation for the normalization L/P by

    O(L² (1/Q + Q/X)) = O(L² P^(-1/2))

for X>=P^(5/3). Thus all but o(X) heights have every retained dyad within o(1) of its mean after normalizing by P/L: e.g. take tolerance L^(-1) and union over O(L) dyads. Apply this separately to B2 and B3 (with each dyad's own u). This proves, outside o(X),

    C(N)/P = integral_(.5+tau)^(1-tau) [b2(u(t))+b3(u(t))] dt + o(1).

For both terms the integral decreases with u because it measures a shrinking nonnegative ordered simplex. Since lambda decreases with t, b2+b3 increases along t. The companion lower-bounds the full integral by 200 left rectangles. Each inner b3 integral uses 200 lower rectangles (lower log at the right endpoint, upper denominator t(1-t) over that cell). Logs are enclosed rationally by the convergent positive atanh series, with power-of-two reduction. It finds the full integral >1.96222465. Throughout u>.06, and b2<3, b3<5 by bounding log((1-t-u)/u)<=log(1/u)<3 and integrating 1/[t(1-t)] from u to 1−2u. Endpoint deletion loses <16tau. Thus the certified compact integral is >1.96206465, proving (2). This differs essentially from numerical sampling of putative Goldbach counterexamples.

### 3. Why exact subtraction of semiprimes alone misses the critical target

We give a barrier for the method consisting of the ordinary upper linear-sieve main term followed by subtracting the actual B2 incidences; the sieve error is optimistically zero. Grant a fixed full level lambda=1/2 in all dyads and allow arbitrary cutoff u in a compact subset of (0,1/2], including choices dependent on t. At generic heights the semiprime mass per dyad is [b2(u)+o(1)]P log 2/L, from the argument above. This also holds simultaneously for adaptive u bounded away from zero: use a fixed mesh of cutoffs, monotonicity of B2(u) and continuity of b2, the finite union of the variance estimates, then refine the mesh. At u=1/2 the semiprime set is empty; no difficulty occurs there. We do not assert uniformity for arbitrary subpower cutoffs u(P) tending to zero without further error analysis.

Let s=lambda/u. The residual cost on a strip of total log_P width 1/2, if the level and s were constant, is

    R_lambda(s) = e^(-gamma) s F(s)/(2lambda) − (1/2) log(s/lambda−1),

with s>=2lambda and z<=sqrt(D) requiring s>=2 in the factorable sieve; we can optimistically allow all s>=max(1,2lambda) for a stronger barrier.

* For s<=3 the minimum over the allowed interval is at s=3.
* For 3<=s<=4 write y=s−3. Then log(1+x)>=x−x²/2 and (2+x)^(-1)>=1/2−x/4, all nonnegative on [0,1]. Integrate their product to obtain the rigorous lower bound

      R_lambda(s) >= (1 + y²/4 − y³/6 + y^4/32)/lambda
                     − (1/2) log((3+y)/lambda−1).

  The polynomial is increasing on [0,1]. Interval lower endpoints for the polynomial, upper endpoints for the log, on 4,000 cells give a strict rationally certified lower bound.
* For s>=4 use classical F(s)>=1 and e^(-gamma)>11/20. The resulting lower function (11/20)s/(2lambda)−log(s/lambda−1)/2 is increasing for s>=4 at each of lambda=.5,.502,.525. The elementary numerical inequality e^(-gamma)>11/20 follows from gamma<H_64−log 64<.59 and a Taylor upper bound for exp(.59).

The companion gives lower bounds >1.17379210 at lambda=.5, >1.16809189 at .502, >1.10633623 at .525, and checks s<=3 and s>=4 separately. In particular even granting .502 everywhere leaves the cost >7/6. For the optimistic piecewise envelope .525 over [.5,.535], .5 over [.535,1], the certificate gives the weighted lower bound .07*1.106+.93*1.1735>7/6. This statement is solely about the specified architecture and optimistic levels, not a claim that all future feasible levels are below this envelope. Numerically optimizing the exact F(s) at lambda=.5 gives s~3.226, cost ~1.17417. No claimed analytic estimate on prime rows is inferred from this optimization.

### 4. The ordinary Buchstab recursion at the same level cannot supply the missing correction

It is tempting to get the composite lower bound by marking the least prime p>P^u and lower-sieving the cofactor, using only the same level P^lambda. If p=P^v, the cofactor level is at most P^(lambda-v) and the least-prime cutoff is p, so the generic lower-sieve function is f(lambda/v−1), positive only for v<lambda/3. Even grant the requisite uniform marked remainders at that level; the lower main contribution for ALL rough composites from this first least-prime step is of the usual Buchstab size

    e^(-gamma) integral_u^(lambda/3) f(lambda/v−1) dv/v².

This is an optimistic generic composite term, not necessarily a lower bound on precisely Omega=2,3. Substitution w=lambda/v and the delay equation (wF(w))'=f(w−1) show the exact cancellation

    e^(-gamma) F(lambda/u)/u
       − e^(-gamma) integral_u^(lambda/3) f(lambda/v−1) dv/v²
       = 2/lambda.

Thus the standard recursive subtraction at the unchanged factorable level yields no gain over the original 2/lambda budget (when u<=lambda/3). To exploit the concrete C(N) correction in (1) one needs independent distribution information about the two- and three-prime label sequences, not simply this standard lower sieve or an averaged-in-N result. This is the first explicit analytic target.

## First unsupported estimate / gaps

The remainder estimates underlying FA and F are research proposals (cross-audited but not independently human/formally verified); the change to z=D^(2/7) uses their full bounded-coefficient forms. No uniform pointwise lower bound of 1.94P on C(N) is known. In particular (2) is an almost-all result, consistent with one bad N. The upper bound conditional on FA/F is enough if a uniform lower bound on the specified composite incidence sequence for actual bad heights can be proved. Complementary bands, effectivity and the analytic inputs are not closed.

The Python companion provides exact rational certificates for all scalar bounds and 181,260 exact finite partition comparisons for prime/semiprime/triple/other sifted labels. The finite comparison uses fixed small cutoffs 3,5,7 and is only an arithmetic identity check, not an asymptotic or a Goldbach proof. Lean/Lake not executable in this environment. No paid API calls or reruns; no modification of main.

## Quantitative gain (or quantified obstruction)

The original FA/F prime-only cost at the critical endpoint is about 2.9523 vs required 1.16667. At the smaller linear-sieve cutoff s=7/2 the rigorous sifted upper coefficient is <3.099 including endpoint strips. An independently established pointwise composite-label correction of 1.94 suffices, vs a proven mean coefficient >1.962. All hypothetical bad heights must exhibit a deficit of at least .029 normalized units from this certified generic lower level. The semiprime-only barrier shows why the triple layer really matters at these levels. This is a new criterion and scalar/mean calculation, not a new bound on actual prime incidence below 7/6.

## Next action

Attack the lower distribution bound for actual odd two-/three-prime label products, with least factors >P^(2 lambda(t)/7), on arbitrary even shifts N and q in the middle dyads. Seek a factorable trilinear Type II/III estimate or a marked lower sieve exceeding the exact unchanged-level cancellation in §4. Test any candidate estimate against the uniform threshold 1.94 and the required all-height quantifier.
