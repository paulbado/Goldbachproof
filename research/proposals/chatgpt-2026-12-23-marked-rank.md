# Mur II. A marked cofactor gives a one-third gap in the critical prime rank

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, actual witnesses in deterministic rank segments and joint row restrictions
- **Status:** proposal for independent audit. Asymptotic, no numerical starting point. No pointwise exclusion of an isolated bad family.
- **Assumptions:** [Heath-Brown and Pierce, Burgess bounds for short mixed character sums, Theorems 1.2 and 1.7](https://arxiv.org/pdf/1404.1677) (both unconditional), ordinary PNT (for example modulus one in the statement immediately before (1.1) of [Dey and Savalia](https://arxiv.org/pdf/2301.12669)) and its partial summation consequence for prime reciprocal sums. Finite character orthogonality, Fourier inversion and the Gaussian transform. Mean values and the elementary progression sieve needed below are proved here.
- **Dependencies:** Compare [#69](https://github.com/paulbado/Goldbachproof/pull/69), [#73](https://github.com/paulbado/Goldbachproof/pull/73) at c9a01ddcfa1b34f613bfce0dba143bd83c2fe0fc and [#78](https://github.com/paulbado/Goldbachproof/pull/78) at 82e6b9ed257ab455a40935998d99339ff28a93e8. No FI interval theorem, distribution hypothesis on primes, or transfer from multiplicative triples is used. The prime rank modulus matters.

## Statement

Use natural logarithms. P tends to infinity through primes, L=log P, p is any odd prime comparable to P, j is arbitrary modulo p, X=P^K and x is comparable to X. Keep all comparability constants fixed. Write J for the even N in [x,x+Y] congruent to j mod p. For a set of primes B above P put

    w_l(N) = sum_(q in B) 1_(q divides N-l),      I0 = {odd primes l<=P}.

In every application min(B)^2 exceeds x+Y, so w is an indicator. Rows in a test set I are selected from I0. Every w=1 violates the restricted support condition.

**A. Endpoint with a logarithmic loss.** Fix 0<eta<1. Uniformly on 5/3 <= K <= 3-eta set

    h=(K-1)/2,    A=6000h,    Q=P^(1+h),
    Y=Q L^(A+20),     B={primes in (Q,2Q]}.

For every I of size at least P/L²,

    sum_(N in J,l in I) w_l(N) >> |J| |I| / L².                     (1)

In particular, uniformly in every such rank segment, all but O(P/L²) individual prime rows have >> |J|/L² witnesses each, by applying (1) to the set of rows below half the implied constant. This exceptional set may depend on the segment.

At K=5/3 the maximal run of bad heights, counted in **terms of the even rank progression** within [X,2X], is

    O(P^(1/3) (log P)^2020).

Indeed the step is 2p and every interval of length Y has a witness. This changes the exponent 7/18 of #69 to 1/3, a gain of 1/18 up to logarithms. On 5/3<=K<2 the power gain over #69 is (2-K)/6. The large log power makes this an asymptotic result.

**B. Interior with the full mean.** For fixed 5/4<K<3 take

    0<gamma<min(K-5/4,(K-1)/2),     Y=P^(K-gamma),
    max(1+gamma,K-1,K/2) < a < b < K-max(gamma,1/4).

The interval for a,b is nonempty by these inequalities. Take B to be all primes in (P^a,P^b]. For each fixed tolerance t0>0 there exists kappa>0 such that for all sufficiently large P, simultaneously for every I of size >= P^(1-kappa),

    | sum_(N in J,l in I) w_l(N) / (|I||J|) - log(b/a) | < t0.       (2)

Consequently for each segment all but at most 2 P^(1-kappa) single rows obey the same tolerance (apply the test separately to both tails). The exponent kappa may depend on the tolerance. In particular there is convergence to the full mean for any fixed positive relative size of I. For 5/4<K<3/2 this gives gap exponent 1/4+epsilon. For 3/2<=K<5/3 it gives (K-1)/2+epsilon.

**C. Common witnesses on a growing list of prescribed segments.** At K=5/3, gamma=.32, a=1.322, b=1.332 there is an explicit lower bound

    sum_(N in J,l in I) w_l(N) > |J||I|/25000
    whenever |I| >= P^(1-10^(-7)).                                  (3)

For ANY list of at most floor(8*10^(-9) log P) such segments (p, j and x may vary, repetitions allowed), one can choose one height from each, all distinct, with at least P^(1-10^(-7)) common prime rows carrying witnesses on every chosen height. The large prime divisors may differ. This concerns actual heights in prescribed segments, without a ratio condition.

**D. Extra congruences.** In A one can additionally require N congruent to any parity-compatible residue k modulo **any** integer d<=L^.1. In C one can take **any d<=P^(.000001)**, even or composite, separately for each prescribed segment. Use the size of the refined J throughout. The interval length Y in heights stays the same. In particular (3) holds at each such refinement, and the common rows can be found despite the extra conditions. This does not extend (2) to composite moduli.

## Proof or derivation

### 1. Introduce a small prime divisor of the cofactor

Write N=l+qu and mark every prime v in a chosen range dividing u, so u=vw with w odd. For a fixed smooth cutoff f of compact support on the real line, sum with weight

    f((qvw-x)/Y).

We can replace the indicator of N in the segment by upper and lower bounds of this form when counting nonnegative quantities. Indeed P/Y=o(1). Use a lower cutoff between zero and one supported strictly inside (0,1), and an upper cutoff at least one on a fixed slightly enlarged interval containing [0,1]. Their integrals can be arbitrarily close to one by choosing them first. Congruence and parity are still imposed exactly.

Use dyads Q<q<=2Q and R<v<=2R clipped to the specified prime ranges. Put W=X/(QR), D=X/Y. On the support w is in [cW,CW] for fixed positive constants chosen to include all possible values. We have 0<u<p in every box for large P, since X/Q=o(P). Both q and v are units mod p. Delete rows l congruent to j, at most O(1), as they give no incidences. Let I' be the remainder. For characters modulo p put

    A_chi = sum_(l in I') conjugate(chi(j-l)),
    B_chi(t) = sum_q chi(q) q^(it),     V_chi(t)=sum_v chi(v) v^(it),
    U_chi(t) = sum_(cW<=w<=CW, w odd) chi(w) w^(it).

Let E denote the average over all p-1 characters. Then E|A_chi|² << |I| by bounded residue multiplicity. Fourier inversion in log(qvw/X) and orthogonality express the box sum as the integral of E[A B V U] times a kernel bounded for each fixed n by

    O_f,n(D^-1 (1+|t|/D)^(-n)).                                    (4)

Indeed the function of log scale has support length O(1/D), with derivatives of order n bounded by O(D^n). The factor 1/(2 pi) is included in the kernel.

For the principal character, count odd w directly. The sum over w is Y/(2qv) times the integral of f, plus O_f(1) by bounded variation. Hence the total principal answer is

    (|I'| Y/(2(p-1))) (integral f) sum_q 1/q sum_v 1/v              (5)

up to additive error O_f(|I|/p times the number of (q,v) pairs). In fact for each pair the relative scale of the rounding error compared with Y/(qv) is O(D/W). This tends to zero as a power in B,C and is O(L^-20) in A.

### 2. Hybrid mean bounds and the split at large values

For any interval of frequencies [-T,T], T>=1,

    E integral |B_chi(t)|² dt << (T + Q/p) Q/L.                    (6)

Majorize the interval by a constant times exp(-(t/T)^2). Orthogonality leaves only q congruent to q' modulo p. The absolute kernel is O(T exp(-c T² (q-q')²/Q²)). Summing in q' with spacing p gives O(T+Q/p) per q. Use PNT just for the whole dyad. Without character averaging the same argument with spacing one gives for each chi

    integral |U_chi(t)/W|² dt << 1+T/W.                             (7)

For every integer m>=1, even growing with P,

    integral |V_chi(t)/R|^(2m) dt
      << (T+(2R)^m) m! (2R)^m / R^(2m).                            (8)

Expand the mth power as a polynomial in n^(it). Its coefficient magnitudes are at most the number of ordered representations of n by m primes in the dyad. Each multiplicity is at most m! by unique factorization, and their sum is <=(2R)^m. Apply the same Gaussian argument with maximum index (2R)^m and spacing one, using 2|ab|<=|a|²+|b|². The absolute constant is independent of m.

Take T>=D with T<=min(W,Q/p). Assume a bound for all nonprincipal chi

    sup_(|t|<=T) |U_chi(t)/W| << P^(-s).

For 0<z<1, on |V|<=z R use (7). On its complement use (8) for the measure, the trivial bound |V|<=2R and the saving on U. If T<=(2R)^m this proves uniformly

    integral_(|t|<=T) |V_chi(t) U_chi(t)/(RW)|² dt
        << z² + P^(-2s) z^(-2m) 4^m m! =: O(E0²).                (9)

This is the source of the gain. Only the sparse set of frequencies where the short factor is large requires pointwise mixed character cancellation.

Cauchy over characters AND frequency, with (4), (6) and (9), now bounds the nonprincipal contribution by

    O(D^-1 Q/sqrt(p L) sqrt(|I|) R W E0).
    Dividing by |I|Y/p gives O(sqrt(p/(|I| L)) E0).                (10)

For |t|>T, use dyadic shells of size F>=T. Use (6), (7), |V|<=2R and the decay in (4). In (10) replace E0 by

    sum_F (F/D)^(-n) sqrt((1+Fp/Q)(1+F/W)) << (T/D)^(-n),

for n>=2 since T<=min(Q/p,W). This avoids multiplying a logarithmic tail by a trivial polynomial loss.

### 3. Endpoint calculation

In A take v prime in (R,2R] with R=L^A. Thus W=P^h/L^A. Set T=P^h/L^(A+10), so T/D=L^10 and W/T=L^10. There is just one box.

For the mixed estimate on U remove even w by writing w=2w' and subtracting, hence only ordinary intervals on scale W are needed. On blocks of length floor(P^.29), approximate t log w by its degree-seven Taylor polynomial at the left endpoint. The error is

    O(T(P^.29/W)^8) <= P^(h-8(h-.29)+o(1)) <= P^(-.013+o(1)).

Divide the polynomial by 2 pi in the e(x)=exp(2 pi i x) convention. Apply Heath-Brown–Pierce Theorem 1.7 with degree 7, r=56, degree sum 28, epsilon=.00001. The requirements r>=7*6 and block length <p^(1/2+1/(4(r-28))) hold. At t=0 use continuity and uniformity in the coefficients. The relative saving exponent on full blocks is

    .29/56 - 29/(4*56*28) - .00001 > .00053.

One final partial block costs O(P^.29), negligible since h>=1/3. Thus take s=.00053 uniformly.

Now set z=L^-2 and m=ceil((h+.005)L/(A log L)). We have (2R)^m>=T. Since log(m!)<=m log m,

    log(z^(-2m) 4^m m!) / L <= 5(h+.005)/(6000h)+o(1) < .00085

eventually, uniformly in h. Thus the exceptional-frequency term of (9) is O(P^(-.0002)), and E0 << L^-2. In (10) with |I|>=P/L² this gives O(L^(-3/2)), including the tail. The normalized principal lower bound from (5) is >>1/(L log L) by ordinary PNT in the two dyads. The nonprincipal error is smaller.

Each actual cofactor u has at most O(L/log L) distinct markers since v>L^A and u<p. Removing the multiplicity gives (1), as |J|=Y/(2p)+O(1). All constants here can be taken uniform on the indicated closed band.

### 4. Interior marked asymptotic

Choose fixed 0<delta<rho sufficiently small that K-b-rho>max(gamma,1/4) and 2rho<K-b. Mark the primes in (P^delta,P^rho]. Dyads can start at the lower endpoints and be clipped at the upper endpoints. Write omega(u) for the number of distinct such divisors and M for their reciprocal sum. Choose T=P^(gamma+nu) for a sufficiently small fixed nu>0 that T<min(W,Q/p) throughout. We first prove, for some kappa>0, uniformly for |I|>=P^(1-kappa),

    sum_(N in J,l in I,q in B with q dividing N-l) omega((N-l)/q)
      / (|I||J|) = M sum_(q in B) 1/q + o(1).                      (11)

Write w0=K-b-rho>1/4. Choose a fixed beta strictly between 1/4 and min(w0,1/2). On blocks of length floor(P^beta), use a fixed Taylor degree d with (d+1)(w0-beta)>gamma+nu. Thus the same phase approximation as in §3 has power-small error. Theorem 1.2 of Heath-Brown–Pierce with a sufficiently large fixed r gives a relative saving exponent before logarithms

    (beta-1/4)/r - (1+d(d+1)/2)/(4r²)>0.

The length condition is automatic, and a single leftover block saves w0-beta up to constants. Thus some s>0 works in (9). Choose a fixed m with m delta>gamma+nu and then z=P^(-e) with 0<e<s/(m+1). This gives E0 << P^(-e). Choose kappa<min(1,2e) positive and n large in the tail estimate. The O(L²) boxes in (10) together give o(1) after normalization. Equation (5), then squeezing the two fixed cutoff integrals to one, proves (11). The exponent kappa is independent of the fixed cutoffs. No uniformity as delta tends to zero is needed.

### 5. Removal of the weight for the full mean

We give the details because the abundance of marked incidences alone need not give the unweighted mean. For each q dyad put Z=X/Q. The possible u lie in [cZ,CZ] and, uniformly there in the sense of summation,

    sum_(u in [cZ,CZ]) (omega(u)-M)^2 << Z (M+1).

Indeed, expanding and counting multiples gives diagonal variance at most the interval length times M, and floor errors O(P^(2rho)+M P^rho+M²)=o(Z) for fixed delta,rho. The leading constant is independent of delta. Hence sum |omega(u)-M| << Z sqrt(M+1).

Fix l,u. The possible primes q lie in an interval of length Y/u and one residue (j-l)/u modulo p. A zero residue is impossible. In any other residue the number is

    << Y/(up L),                                                     (12)

since H=Y/(up) >> P^(a-gamma-1) grows as a fixed power. Here is a short sieve proof for this use. Sieve the H+O(1) consecutive indices of the progression with squarefree d<=D0=H^.2. We have D0<p since H<<Q/p<<P² (b<K<3), and every q counted is larger than D0. One residue is removed per prime. The Selberg square with lambda_1=1 has main quadratic form

    sum_(d,e) lambda_d lambda_e / lcm(d,e) = sum_k phi(k) y_k²,
    y_k=sum_(k|d) lambda_d/d.

Use y_k=mu(k)/(phi(k) G) for k<=D0 with G=sum_(k<=D0) mu(k)²/phi(k). Inversion gives lambda_1=1 and |lambda_d|<=d/phi(d)<=d. Thus the count is <=H/G+O(D0^4), by counting a single residue modulo each lcm. Also G>>log D0 by harmonic summation over squarefree integers (the union bound for divisibility by squares excludes at most sum_(n>=2) n^-2<1 of them in any initial range, up to flooring). This proves (12).

For each l separately, multiply the absolute deviations by (12) and sum over u. The error in replacing omega by M is << Y sqrt(M+1)/(p L) on the dyad, hence <<Y sqrt(M+1)/p over the entire band. The implied constant is independent of delta. Therefore (11) divided by M differs from the unweighted normalized mean by O(sqrt(M+1)/M). First fix rho, then choose delta sufficiently small since M tends to log(rho/delta). For that fixed choice take P sufficiently large. Prime partial summation gives sum_(q in B) 1/q tending to log(b/a). This proves (2) with its stated order of quantifiers.

### 6. Explicit common rows

For C take delta=.003, rho=.006, T=P^.322 and block exponent beta=.275. Then W has exponent at least 5/3-1.332-.006>.3286, and Q/p has exponent at least .322 up to a constant. If p/P>1, replace T by a sufficiently small fixed constant times P^.322 so that T<=Q/p. Taylor degree six gives phase error O(P^(-.05)), and Theorem 1.2 with r=500 gives relative exponent before logs

    .275/500 - 522/(4*500²) > .000025.

Take s=.000025, m=110, e=10^(-7), kappa=10^(-7). Then .003 m>.322 and 2s-2me>2e. Thus (11) holds. Every multiplicity is at most 116 since 116*.003>5/3-1.322 and x is comparable to X. Therefore the unweighted mean has lower limit at least

    log(2) log(1332/1322)/116 > .69 (10/1332)/116 > 1/25000.

This proves (3). Starting with I0, at each step restrict the remaining rows to the witnesses on a chosen height from the next segment. Even after excluding all previously chosen heights, (3) gives a choice retaining at least 1/26000 of the remaining rows since |J| grows as a power and at most O(L) heights are excluded. Throughout the construction

    |I0| (26000)^(-8*10^(-9) L) >= P^(1-10^(-7))

eventually, by PNT and log(26000)<11. This proves the common-row assertion.

### 7. Refined ranks without a primitive character estimate at composite conductor

Take J with the extra condition in D, and put b0=lcm(2,d). Then p is coprime to b0, and |J|=Y/(p b0)+O(1). In both cases q,v>d for sufficiently large P. For each l,q,v the integer w must lie in **one** residue modulo b0, obtained by solving

    w = (k-l)/(qv) mod d,    w odd.

For even d the condition k even is sufficient. The residue may be a nonunit, which is allowed. The class modulo p is still handled by the same characters as before. In (5) replace 2 by b0, with the same O(1) rounding error per pair per row before division by p-1, hence relative scale O(b0 D/W). Here D=X/Y throughout this proof. This factor tends to zero in both cases.

To separate the nonprincipal sum, partition q, v and w by residue modulo b0. For each of at most b0³ choices, retain precisely those rows l with l+qvw congruent to k modulo d, and continue to require w odd. The row restriction is now independent of the summation variables within the box. Bounds (6)–(8) remain valid with unchanged right sides by the very same spacing and coefficient arguments, and E|A_chi|² << |I|. The bound on U is still available. Indeed w=b0 n+r gives

    chi(w)=chi(b0) chi(n+c),    c = r/b0 mod p.

Approximate t log(b0 n+r) on blocks of n of length floor(P^beta) with Taylor error O(T(b0 P^beta/W)^(degree+1)). Translate the polynomial by the integer representative of c to use the mixed bound. Both the starting point and polynomial coefficients are unrestricted. The last block still costs O(P^beta) compared with the original W, and the bound on the full blocks may simply be normalized by W. This works also for r=0. No division by the w class modulo d is made.

Thus the only extra loss charged in (10), normalized now relative to |I| Y/(p b0), is at most b0^4. For A we have beta=.29, b0<=2L^.1, so all power margins of §3 survive. The normalized error is O(L^(-1.5+.4))=o(1/(L log L)). This proves the refinement of (1).

For C use the same markers as §6 but the stronger Theorem 1.7 and degree seven as in §3. Set beta=.286. The exponent before including b0 in the Taylor error is

    .322 - 8*(5/3-1.332-.006-.286) < -.019.

Even adding 8*.000001 leaves more than enough saving. With r=56, degree sum 28, epsilon=.00001, one has

    .286/56 - 29/(4*56*28) - .00001 > .00047.

Take s=.00047, m=110 and e=.0000042. Then 2s>222e, so E0 << P^(-e) as in §4. The exponent of the total loss in (10) is at most

    4*.000001 + .0000001/2 < .0000042

before logarithms. This leaves a fixed power after summing boxes and choosing n in (4) sufficiently large. The same marked asymptotic normalized by the refined |J| follows. The multiplicity bound and greedy intersection proof are unchanged since even the refined segments contain a power of P terms. The comparison with #69 is between different parameter ranges. The present refinement uses much smaller additional moduli than P^.01 and permits general factorizations at gamma=.32.

## First unsupported estimate / gaps

The proof does not control a single prescribed height. In the critical block the present mean bounds need both Q/p and W=X/(QR) at least the frequency cutoff T comparable to X/Y or larger. Their product is X/(pR). At Y=P^(4/3-c) with c>0 the product is smaller than (X/Y)² by a factor of order R P^(2c). Thus merely improving the pointwise mixed character bound on U without treating this simultaneous loss does not extend the bounded-mean regime of §§2–3. This is a limitation of the stated argument. No lower bound on the true maximal gap follows. No assertion for a general composite rank modulus outside the refinements in D, or for K=3. No numerical P0.

## Quantitative gain (or quantified obstruction)

The main improvement is the prime rank gap of (1) and the row-uniform interior estimate (2). The extra small prime splits a cofactor polynomial into two factors. The long factor can be treated in squared mean except where the short prime factor is large. Factorial moments make that exceptional set small even for a logarithmic marker size. There is no need to assume prime equidistribution in short intervals.

The companion script checks exponent margins, factorial bounds and incidence identities on 1,967 nonempty rank classes at small primes, along with 120 finite character comparisons. It also tests a deliberately stronger log-free finite variant. At P=17, p=13, j=0 the only even height in (floor(P^(5/3)), floor(P^(5/3))+floor(P^(4/3))] in this class is 130 and no odd prime row has a divisor in (P^(4/3),2P^(4/3)]. This rules out that finite extrapolation only. An additional 480 refined CRT tests include 36 nonunit w incidences. The small test markers 3,5,7 check the identity, not the asymptotic scale. Lean checks finite exponent arithmetic and inequalities only.

## Next action

Audit the growing-moment constants in (8)–(9), the per-row deweighting and the two plane-wave mean bounds. To go below the one-third gap, seek cancellation between the frequency and the residue condition after the two separate mean estimates become lossy.
