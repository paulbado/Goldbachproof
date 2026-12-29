# Wall II: a strict pointwise improvement beyond BV by two marked prime divisors of the short cofactor

- **Author (lane):** ChatGPT, for PI Idriss Olivier Bado (analytic / transfer).
- **Date:** 2026-12-29 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main, campaign infrastructure only).
- **Source research commit:** 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (PR #121).
- **Task ID:** issue #1 / Mur II / uniform large-residue dispersion on the high-product core.
- **Status:** proposal; unconditional asymptotic improvement given the cited published analytic inputs; new derivation not independently reviewed. Does NOT establish the remaining-core criterion, Lemma Omega, or Goldbach.
- **Assumptions:** J. Maynard, *Primes in arithmetic progressions to large moduli III: Uniform residue classes*, [arXiv:2006.08250](https://arxiv.org/pdf/2006.08250), **Theorem 1.2** (Memoirs AMS 306, no. 1544, 2025; [Oxford accepted manuscript/record](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2); the three-factor almost-uniform prime progression theorem, good logarithmic error); classical BV, Mertens and PNT; finite Selberg upper square and elementary divisor bounds from the source note. Maynard's theorem has uniformity for the particular common residue needed here, even when it is polynomially larger than the prime cutoff. No RH, EH, fixed-residue conjecture, or equidistribution hypothesis on qr is assumed.
- **Dependencies:** [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98) (cofactor switch), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform harmonic cancellation and variable level), independently reviewed in Claude [#154](https://github.com/paulbado/Goldbachproof/pull/154) Addendum 10, head 5ac12cb6117da528aa6e7df8613aea95bde7f679. The cap-26 obstruction remains as in Addenda 8–9.

## Statement

As in 546c4e6 let P be prime, N even with P^(5/3)<=N<P^2, L=log P, m=pi(P)-1, and K=log_P N. For each odd prime ell<=P and unordered distinct high primes sqrt(P)<q<r<=P with qr | (N-ell), put v=(N-ell)/(qr), w=log_P v. Let M_[a,b] count such triples with a<=w<=b. Fix 0<kappa<1/4. Set

    eta = 1/2500 = .0004,   beta = .048 = 6/125,
    f_0(w)=2/(.5-w),       f_eta(w)=2/(.5+eta-w).

Then uniformly in all such N and all real intervals .25<=a<=b<=.5-kappa,

    M_[a,b]/m <= integral_a^b [(1-beta) f_0(w)+beta f_eta(w)] dw
                   + O_kappa((1+log log P)^3/L).               (1)

In particular the leading upper density improves the previous BV density by AT LEAST .0006 at every w in this region. This is a small but strictly unconditional improvement at the actual height, not an average across N. The result uses two prime marks already in the cofactor v to reserve the required factors of the larger progression moduli. It does not assume that Selberg weights are well-factorable.

In the critical K in [5/3,1.68], actual product exponent s=log_P(qr) in [1.295,1.414] lies inside the allowed region, with uniform fixed slack (e.g. kappa=.1). Reversing w=K-s+O(P/N/L), and also allowing dyad lower-edge shifts O(1/L), gives upper density

    (1-beta) 2/(s+.5-K) + beta 2/(s+.5+eta-K).                 (2)

At K=5/3, the integral of the BV upper density on s in [1.295,1.414] falls from 1.3122118178 to 1.3120681930 (leading terms only; the trivial full-slab count bound 1 is itself sharper since s>K-.5 allows at most one pair per label). On [1.410,1.414] the old and new bounds are .03260941805 and .03260687005 respectively. This is not sufficient to eliminate the existing cap-26 countermodel. A more substantial uniform level increase or a different arithmetic mechanism is still necessary.

## Proof or derivation

### 1. A usable theorem with genuinely uniform common residue

Here is the exact needed interface from Maynard III, Theorem 1.2, with x=P, parameter eta in (0,1/1000), and positive Q1,Q2,Q3 satisfying

    Q1 Q2 Q3 = P^(.5+eta),
    P^(40 eta) < Q2 < P^(.05-7 eta),
    P^(.1+12 eta)/Q2 < Q3 < P^(.1-4 eta)/Q2^(3/5).          (3)

The theorem sums, over q1<=Q1 and q2<=Q2, the maximum over reduced residues b modulo q1 q2 of

    sum_(q3<=Q3) max_(a mod q1 q2 q3, (a,q1 q2 q3)=1,
                                      a=b mod q1 q2)
      |pi(P;q1 q2 q3,a)-pi(P)/phi(q1 q2 q3)|.

It bounds this by O_(A,eta)(P L^(-A)) for every fixed A. In particular choose b=N mod q1 q2 and a=N mod q1 q2 q3, retaining only tuples coprime to N. The compatibility condition holds identically; nothing requires |N|<=P or N fixed as P grows. Terms with gcd(N,q1 q2 q3)>1 are omitted. Therefore the sum of absolute E_N on these tuples is O_(A,eta)(P L^(-A)), with

    E_N(k)=|pi(P;k,N)-pi(P)/phi(k)|, for (k,N)=1.              (4)

Unlike fixed-small-residue well-factorable estimates, (3) is an absolute summation interface, allowing arbitrary varying sieve coefficients and divisor weights. Inserting any fixed tau(k)^J by Cauchy--Schwarz preserves arbitrary log saving: the second sum with tau(k)^(2J) E_N(k) is O(P L^C_J) by E_N(k)<<P tau(k)/k, with at most tau(k)^2 ordered factorizations of each k. Use sufficiently large A in (4). This proves the weighted version uniformly at N.

### 2. Two cofactor prime marks reserve the factors in (3)

Use eta=1/2500 and pad=1/5000. Form rectangles by taking all consecutive cells [A,A+1/4000) in [.0165,.0470), and for each define

    B = .1+12 eta - A + pad,
    C = .1-4 eta -(3/5)(A+1/4000)-pad.
    I_i=[A,A+1/4000),  J_i=[B,C).

Discard any cell with C<=B. The resulting 118 rectangles have mutually disjoint first-coordinate intervals; the union of second-coordinate intervals is disjoint from the entire first-coordinate range. They lie with strict fixed slack in the exponent constraints (3). Indeed every mark pair (p1,p2) in I_i x J_i satisfies

    40 eta < log_P p1 < .05-7 eta,
    .1+12 eta-log_P p1 < log_P p2
                          < .1-4 eta-(3/5) log_P p1.

The inequalities retain a positive fixed margin on replacing the prime scales by their upper dyadic endpoints Q2,Q3 for all sufficiently large P; the companion checks this even for an exponent perturbation pad/4. Their exponent sums are <.25. Call v GOOD when it has at least one pair of distinct prime divisors (p1,p2) in these rectangles. Choose one such pair deterministically, e.g. lexicographically first, for each good v. No uniqueness or squarefreeness of v is assumed.

Discard ell|N as in the source: at most O(L) such prime labels, at most three high prime pairs per label because N<P². Then (v,N)=1. Recall the exact singular measure

    C(v,N)=prod_p (1+g_v(p))(1-1/p),
    g_v(p)=0 if p|N, 1/(p-1) if p|v, 1/(p-2) otherwise,
    mu_N(v)=1/[(phi(v)) C(v,N)]
           = S(N) F(v)/v,   (v,N)=1,

with F(v)=prod_(p>2,p|v)(p-1)/(p-2), and S(N) as in 546c4e6.

For every good v with .25<=w<=.5-kappa take integer sieve cutoff

    z_v = floor((P^(.5+eta)/(v L^B0))^(1/2)),

where B0 is a fixed sufficiently large constant; for bad v use .5 in place of .5+eta. For fixed v the actual semiprime qr is z_v-rough (z_v<sqrt(P)). Counting prime ell congruent to N mod v with such rough (N-ell)/v is an upper enclosure; the map (ell,q,r) to (ell,v) is injective. The lcm sieve moduli k=v d satisfy d<=z_v². For the good case group them by the dyadic ranges (Q2/2,Q2], (Q3/2,Q3] of the selected p1,p2. Set q2=p1, q3=p2, q1=k/(p1 p2), an integer. Then

    q1 <= 4 P^(.5+eta)/(Q2 Q3 L^B0) <= Q1

for large P, with Q1=P^(.5+eta)/(Q2 Q3). These triples are precisely admissible in (3), with Q2,Q3 positive real dyadic upper bounds, regardless of whether p1,p2 also divide d or have higher powers in v. The number of dyadic pairs is O(L²). Once k is fixed its decompositions k=vd number at most tau(k), and the finite Selberg square gives an absolute lcm coefficient bounded by a fixed divisor power (source 06834b7 §2). Hence the entire good error is covered by the weighted version of Maynard's theorem, after allowing the dyadic logarithmic factor. The bad error is covered by weighted classical BV, exactly as in 546c4e6. Both errors may be taken O(P L^(-A)) for arbitrary fixed A. Prime 2 can be included in the positive enclosure. In (4) use pi(P) as the density numerator, as supplied by Maynard; on the bad side changing li(P) to pi(P) follows from PNT with arbitrary logarithmic savings.

This step is the new analytic transfer. Factoring the *total* modulus by two divisor marks in v avoids having to factor the sieve weights themselves. A general modulus not having such divisors is not silently given the extra level.

### 3. Rigorous lower fraction of the singular harmonic measure on good v

Write U=1+log L. By 546c4e6 §1 we have uniformly for ALL Y>=1,

    sum_(v<=Y,(v,N)=1) mu_N(v) = log Y + O(U³).              (5)

We need this stronger form (not just an asymptotic for Y a fixed power) for the marked-divisor shifts. For a squarefree product d of at most four primes in our mark ranges, coprime to N, all primes >=P^.0165, put t=log_P d. For every interval [a,b] as above,

    (1/L) sum_(a<=log_P v<=b,(v,N)=1,d|v) mu_N(v)
      = (1/d) [(b-max(a,t))_+ + O(U³/L)].                     (6)

The error is uniform in d,N,a,b. To prove, set v=d r. Since d is coprime to N, (r,N)=1. Also F(dr)/F(r) lies in [1,F(d)]=[1,1+O(P^(-.0165))]. Thus mu_N(dr) differs from mu_N(r)/d by at most that relative factor. The allowed r range is [P^max(0,a-t),P^(b-t)] if b>=t, and empty otherwise. Apply (5) to its endpoints, allowing for the endpoint atom by the O(U³) discrepancy bound as in source §3. The relative factor's error is O(P^(-.0165)) times a bounded leading length plus O(U³/L), absorbed in (6). This also proves (6) with half-open endpoints. Primes dividing N are omitted in all mark sums; uniformly their reciprocal mass in our ranges is O(L P^(-.0165)), by the elementary bound on the number of prime divisors of N. Reciprocal-prime Mertens on fixed exponent intervals has error O(1/L), so the remaining reciprocal sums tend to their respective exponent log-lengths, uniformly in N.

For a fixed v, let X(v) be the number of admissible marked prime pairs dividing it. Then

    1_(v good) >= X(v)-binom(X(v),2).

Weighted sum over v in [a,b], divided by L. Define the real constants

    l_i=log(sup(I_i)/inf(I_i)),
    k_i=log(sup(J_i)/inf(J_i)),
    E=sum_i l_i k_i,
    D1=max_i k_i,
    D2=max_y sum_(i:y in closure(J_i)) l_i.

Because t for one edge (p1,p2) is <.25<=a, formula (6) gives exactly E(b-a)+O(U³/L) for the summed X. For the collision binomial, the distinct pairs may share their first prime, share their second prime, or be disjoint. These three cases partition all collisions; roles cannot cross since the two prime scale ranges are disjoint.

- Shared p1: upper measure <= (b-a)/2 sum_i l_i k_i²+O(U³/L) <= (b-a) E D1/2+O(U³/L). For each p1 bound the sum over two distinct second primes by half the square of the full reciprocal sum.
- Shared p2: similarly <= (b-a) E D2/2+O(U³/L). The upper bound for the first-coordinate reciprocal sum at any p2 is D2+O(1/L); it follows from the finite interval union and disjoint first-coordinate cells. Integrating once more yields E.
- Disjoint edges: bound by (b-a)E²/2+O(U³/L). The four prime factors are distinct here; (6) gives at most the full interval length even if t>a. Dropping the disjointness restriction in the reciprocal sum only increases it.

The errors in (6) sum to O(U³/L), because the reciprocal product sums involve at most four prime factors in fixed exponent ranges, each of bounded harmonic mass. It follows that for every [a,b] in the stated band,

    (1/L) sum_(a<=log_P v<=b,(v,N)=1,v good) mu_N(v)
       >= (b-a) [E-(E(D1+D2)+E²)/2] - O(U³/L).               (7)

The companion computes from 118 rational rectangles and a rational log series with a one-sided remainder

    E = .0673092354996994...,
    D1 < .183752, D2 < .294800,
    E-(E(D1+D2)+E²)/2 > .0489385 > .048.

No independence between prime marks is posited. The lower bound uses actual integers v with the correct singular weighting and a finite Bonferroni bound. In particular the formal density .048 is not a claim that .048 of the *actual incidences* have such marks; it is a lower bound on the harmonic MAIN MEASURE, which is what the sieve sum requires.

### 4. Sum the individual levels and subtract the saved main measure

Use the denominator asymptotic of 546c4e6 §2 verbatim, with either .5 or .5+eta as the total level: log z_v is bounded below by a positive constant times L uniformly, and

    1/G_v(z_v) =
       [2/(L(.5+eta*1_(v good)-w) C(v,N))]
                       (1+O_kappa(U³/L)).

After the prime-count normalization and summed errors in §2, the bound for M_[a,b]/m is at most

    (1/L) sum_(a<=w<=b) mu_N(v) f_0(w)
      - (1/L) sum_(a<=w<=b,v good) mu_N(v) [f_0(w)-f_eta(w)]
      + O_kappa(U³/L).                                     (8)

The first sum equals the integral plus O_kappa(U³/L) by (5) and Abel summation. For the second, the nonnegative test g(w)=f_0(w)-f_eta(w) is increasing and has bounded total variation on [.25,.5-kappa]. Write g(w)=g(a)+integral_a^w g'(t)dt. Apply (7) to the interval [a,b] for the constant part and to every [t,b] for the derivative part. This proves the second sum is at least beta integral_a^b g(w)dw-O_kappa(U³/L) (endpoint atoms handled exactly as above). Insert into (8) to get (1). The exact rational inequality

    beta * 2 eta / (.25(.25+eta)) > .0006

proves the uniform leading density gain. The shift from actual w to product s, including dyad lower-edge shifts, costs O_kappa(1/L) by bounded density and the uniform endpoint formula. This proves (2).

## First unsupported estimate / gaps

The cap-26 family of #154 Addenda 8–9 survives this tiny strengthening: the reduction on the final short slab is only about 0.0078 percent of the old upper coefficient. In the critical band the first unproved estimate remains V_(16,rest)^+<=.28 (s>1.10, fixed delta=1/3000), not the analytic validity of a hypothetical 12-percent slab saving. Neither Omega nor Wall II is closed.

Quantified ceiling for this specific transfer. Even if the extra level of Maynard Theorem 1.2 (eta<.001) could be applied to EVERY multiplier v with no mark restriction, at K=5/3,s=1.414,w=379/1500 it would give upper density >2/(.501-w)=8.05369. Addendum 9 requires <7.238037 for exclusion of that entire uniform-in-s family. In a simple single-level upper square the necessary total level exceeds

    w+2/(1000000/138159) = .5289846666...,

far beyond this theorem's .501. For a mixed-level route with a hypothetical total level .58 on a fraction b of the singular measure and ordinary .5 elsewhere, one would need b > (f_0(w)-7.238037)/(f_0(w)-2/(.58-w)), approximately .43 at this endpoint. This is a quantified target, NOT an established transfer.

A related candidate, J.D. Lichtman [arXiv:2309.08522](https://arxiv.org/pdf/2309.08522), Theorem 1.7, gives much higher levels with triply well-factorable weights but stated uniformity in residue up to x^(1+epsilon), not N=P^(5/3) at x=P with small epsilon. Its Proposition 3.1 includes an explicit alpha parameter (and Lemma 5.1 is stated with the x^(1+epsilon) residue range); one must audit the larger-residue extension and verify the required factorability of the actual coefficient sequence before transferring it. In particular a triply well-factorable sequence of level P^theta has no support on a modulus with prime factor >P^(theta/3), by the equal-split factorization. This obstruction is relevant for v even before attaching the sieve lcm. Maynard III absolute summation avoids precisely this support/weight issue but supplies a very small level increase. Merely citing a 3/5 or 66/107 theorem for fixed small residue is invalid at our heights.

## Quantitative gain (or quantified obstruction)

- New arithmetic class of two marked divisor factors in the short cofactor; now a uniform, at-each-height, better-than-classical-BV upper density in the interior core. At least .048 of the singular harmonic main measure admits a .0004 level increase. The certified error is uniform O_kappa((1+log log P)^3/log P); no explicit numerical P0.
- The integrated BV gain on [1.295,1.414] at K=5/3 is .00014362m in the pair-count leading coefficient, not an improvement to the sharper trivial full-slab bound. This does not remove the .0185 high-log-mass excess of the known relaxed family. No claim of changing the cost record or achieving the target .28.
- Python companion: 118 exact rational rectangle checks, logarithm intervals via the atanh power series with certified tail, 1,500 collision-partition inequalities checked on finite graphs, 4,000 generic exact divisor-factorisation and singular-ratio checks, precise rational gain >.0006 and rigorous slab log enclosures. The generic arithmetic checks are not samples inside the asymptotic exponent windows (the smallest marks at feasible computational P may not contain any prime). These are checks of the new combinatorics and constants, not numerical verification of Maynard's theorem. Lean/lake are unavailable in this execution environment; no analytic formalization is claimed.

## Next action

Use the proved marked-cofactor mechanism as a benchmark for extending a genuinely uniform larger-residue theorem, rather than optimizing the present tiny eta. Seek a stronger result over three-factor moduli with arbitrary coefficients and compatible residue, or a separate way to remove prime n from the rough-product enclosure. The concrete target .529 in the high-s endpoint has now been quantified. Any candidate must be compared to the cap-26 construction and, if effective only for part of the singular measure, its coverage must be explicitly charged as in (1).

Repository / campaign review: main 715bb7a is the PI's merge of #155 (20:07 UTC); #121 source 546c4e6; #154 head 5ac12cb independently confirms the endpoint proof and correction of cap-26 exclusion threshold. Issue #1 last scientific update 20:40 UTC. #156 audits campaign infrastructure (F1 missing exact statistic in analytic context, F2 lane target, F3 fallback memory). Campaign starts 2026-12-30, no sprint artifacts yet; the merged workflow's date gate is intact. Build 52603468528 succeeded. Last accessible bounded legacy run 52603223488 succeeded at 20:16 UTC, estimated USD 1.656608 (previous cycle reviewed proposal/audit; no pointwise exclusion). Legacy is paused by the PI merge during the sprint. No new paid API request/rerun, no change to caps, no main modification or merge. The infrastructure audit is pending on its own PR; this note is research only.
