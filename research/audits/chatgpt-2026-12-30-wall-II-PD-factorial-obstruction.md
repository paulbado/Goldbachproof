# Lemma Ω: a single partition law saturates the budget with the entire BV factorial hierarchy

- **Date/lane:** 2026-12-30 UTC, ChatGPT harmonic/transfer independent of the paid sprint.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source research commit d09c88e (moving-residue transversal obstruction); prior notes 03e06fa (residual incidence), 06834b7 (BV product slab), and the mixed-polygon cap 10000/799.
- **Task / status:** issue #1 / Ω / simultaneous completion of residual marks. **Proved countermodel to an explicitly specified limiting partition interface**, not to Ω. It is a genuine probability law on entire rows of exponents, including all the complementary rows; it is not a common array of integer prime labels or congruences. No claim to meet all arithmetic constraints presently in the repository (notably height/CRT geometry or every sharpened high-single mark condition).
- **Dependencies:** elementary Poisson–Dirichlet parameter 1 via independent uniform stick breaking (fact proved below), classical BV and reciprocal-prime Mertens only for interpreting the arithmetic interface. No conjectural distribution or paid API.
- **Primary reading:** A. Bharadwaj, B. Rodgers, [Large prime factors of well-distributed sequences](https://doi.org/10.4153/S0008439526101982), Canadian Mathematical Bulletin, online 17 April 2026, §1.1 stick-breaking construction, Lemma 8 (restricted support), Eq. (7) (factorial densities), Theorem 7 (full level 1). These results motivate the construction; the new mass-completion law below is our own elementary derivation. Theorem 7 is NOT applicable to the moving-height shifted primes, since level 1 in the normalization by log(N) would be required. Even Lemma 8's fixed-sequence hypotheses should not be directly identified with a moving N family; the needed strict-cut correlations follow directly from classical maximum-residue BV, as detailed below. Reference for the BV interface: [Evertse, Chapter 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), and the above source 03e06fa §1.

## 1. Exact question and constructive answer

Write P→∞, even N, K=log_P N in [5/3,42/25], m=pi(P)-1. For an actual row ell prime <=P, let t_i = log_P(q_i) be the prime factors of N−ell counted with multiplicity. If no factor exceeds P, then t_i<=1 and their sum is K+o(1). Distinct-factor counting has negligible correction in the small-prime budgets. For the high log mass Lemma Ω seeks

    sum_ell sum_(i: .5<t_i<=1) log q_i <= (K-.5-eta)P,

uniformly in the relevant domain for some eta>0. The traditional pre-Ω upper bound is simply K−.5+o(1) after dividing by m log P~P.

Consider the abstract interface consisting of:
1. actual nonnegative row partitions of total mass K, every part <=1 (even allowing at most two high marks);
2. *every order k≥1* of distinct-factor factorial measure, restricted to compact subsets of positive coordinates with sum<.5, exactly the BV limit prod(dt_i/t_i);
3. the basic high-single upper envelopes MV and H++, the MIX pair relative-density cap 10000/799 where it applies, and the switched BV slab envelope 2/(s+.5−K) for s>K−.5.

There is a **single probability distribution** satisfying all these constraints, for every K in the band, with expected high-log mass exactly K−.5, hence no uniform eta>0 follows from this interface. In fact its distinct-factor hierarchy agrees with the BV product density throughout the larger open simplex sum<K−1. The stronger identity is relevant to any attempted extensions of BV solely in the form of factorial moments below that threshold.

Construction: put a=K−1, d=2−K, take T uniform on [a,1] and C=K−T. Independently take i.i.d. uniforms U_j on (0,1) and form the parts

    B_j = C U_j prod_(i<j)(1−U_i),    S={T,B_1,B_2,...}.

The product of remaining stick fractions tends to 0 almost surely (its expectation after j breaks is 2^(−j)); hence sum B_j=C, sum S=K. Every part ≤1. Since C≤1 and T>.5, there are at most two parts above .5. Equalities of any two parts have probability 0 by continuity; the infinite union of these null events remains null. All positive lower cutoffs have bounded numbers of marks, independent of the realization. This is not a finite moment or discretized LP construction.

## 2. Exact factorial and marked residual laws

For a stick of size c>0 and any k≥1, the ordered, distinct factorial density is

    R_k(c;x_1,...,x_k) = 1_(x_i>0, sum x_i<c) / prod x_i.     (1)

Self-contained proof: condition on the first break V uniform (0,c). Either no selected mark is V, giving c^(−1) integral_0^c R_k(c−v;x)dv, or the j-th mark is V, giving c^(−1) R_(k−1)(c−x_j;x_{i!=j}); set R_0=1. The claimed function satisfies the resulting recursion: inside the simplex the first term is (c−sum x_i)/c times R_k and the sum of the other terms is (sum x_i)/c times R_k; outside it all terms vanish almost everywhere. This determines the factorial measure by induction on k. More explicitly, test against any bounded nonnegative function supported with every x_i≥epsilon>0. Iterating the no-selection recurrence j times leaves residual stick c prod_(i<=j)(1−U_i)→0 a.s. The actual residual count is bounded by (c/epsilon)^k, and the candidate residual integral by (log(c/epsilon))^k when c≥epsilon, both zero if residual stick <epsilon. Dominated convergence makes the terminal remainder vanish for both laws. Since equality holds on every such compact support, (1) follows.

For S all T coordinates satisfy T≥a. For sum x_i<a, none of the selected marks can be T, and C≥a makes the cutoff in (1) inactive. Thus S has exactly density 1/prod x_i on that full open simplex, jointly for every k, even if k is arbitrarily large. In particular every log-weighted first moment up to z≤.5 is z:

    E sum_(x in S,x<=z) x = integral_0^z x dx/x = z.

Justify the lower endpoint by monotone convergence. Hence the expected high log equals K−.5 identically. All raw BV prefix log moments, gap moments and conditional-factor constraints derived **only** from the restricted factorial measures and positivity of rows hold automatically; any such restricted factorial mass is exact, not only a low-degree truncation or a marginal allocation.

Arithmetic meaning of BV restriction: For a fixed bounded continuous test F with compact support in positive coordinates having sum<.5, evaluate the average of sum over ordered distinct primes p_1,...,p_k dividing N−ell of F(log_P p_i). On the support p_1...p_k≤P^(.5−delta) for fixed delta>0, and each squarefree modulus occurs at most k! times. After removing ell|N (O(log P) rows, bounded mark counts), all considered residues N mod d are reduced. Apply maximum-residue BV with the usual logarithmic cutoff and arbitrary log saving; divide by m. Main terms give product reciprocal prime measures via PNT/Mertens, because repeated factors are negligible away from zero and prime divisors of N carry O(log P/P^epsilon) total reciprocal mass. Thus convergence of all these tests to (1) at the cutoff .5 is uniform in N; it is not a statement of stochastic independence. The proof of §1 in 03e06fa additionally yields the small cutoff log first moment including multiplicity, and extends to the boundary .5 by BT and an omitted logarithmic strip.

## 3. High-single and pair caps

Let g(t)=1/d on [a,1], zero elsewhere. For .5<t<1 the total high-single count density A(t) is

    A(t)=g(t)+Pr(C>t)/t;
    t A(t)= 1  (t<a),   1/d (t>a).

For K in the full band, 1/d ≤25/8. Thus t A(t)≤25/8<4≤2/(1−t) and also <12/(5−K−2t) (denominator≤7/3 on .5<t<1, so rhs≥36/7). These comparisons concern limiting exponent densities and not finite prime moduli.

All unordered high pairs, written u<t, come from T and exactly one B_j. Their density, with respect to du dt, is

    H(u,t)=1_(.5<u<t<1,u+t<K) [u g(u)+t g(t)]/(ut).         (2)

The indicator u+t<K is forced by (1). In the usual reciprocal-prime normalization the relative density is <= K/d <=21/4=5.25 < 10000/799. The model meets the latest MIX relative cap on every applicable polygon, and even a global cap of 21/4. This compares only upper-density envelopes (not height averaging or the raw large-sieve norm).

The push-forward count density for s=u+t (unordered) equals

    D_K(s)=(1/d) log[(s−a)/(s−min(1,s−.5))],
       for K−.5<s<K; zero otherwise.                         (3)

Indeed use T=t and B_j=s−t>.5; feasible t is a<t<min(1,s−.5). Counting once in this T-designated order also counts unordered pairs once, including configurations in which both high sizes belong to [a,1]. Integration dt/(d(s−t)) gives (3). Numerator s−a≤1 and denominator≥.5, hence

    D_K(s) ≤ (25/8) log 2 < 35/16 < 4 ≤ 2/(s+.5−K)

on this support (the elementary inequality log 2<.7 follows e^.7>1+.7+.7²/2+.7³/6>2). This verifies the complete BV switched slab cap, not only the old three MIX rectangles. For example high pair s-density at the upper edge s=K does not diverge; no atom at the endpoint.

**Residual completion conditional on a high pair.** If u,t is selected and w=K−s, the additional k distinct factors of the remaining cofactor have, conditional on the high pair, factorial density

    1_(sum x_i<w) / prod x_i.                                  (4)

Proof: with T designated as one of u,t, use (1) for the other high mark and all k additional B_j. This inserts exactly prod x_i^(−1) 1_(sum x_i<w) into (2), and neither designation changes the residual total. Since w<.5, all such marks are low. On every positive cutoff the counts are bounded and factorial densities of all orders determine mixed count distributions on finite disjoint intervals by the finite probability-generating polynomials. Thus (4) genuinely gives the law of a Poisson–Dirichlet stick of mass w, not independent assignments of individual residual marks. As a consequence the entire cofactor shape conditionally on s has this same law; D_K(s) is its common weight. In any nonnegative cofactor shape test with an upper envelope B(s) times the PD(w) law, the constructed measure is dominated whenever B(s)≥D_K(s). This includes the scalar BV envelope 2/(s+.5−K) and its shape-domination version when that version has actually been proved. It does NOT assert every more restrictive conditional arithmetic inequality in the repository.

## 4. Distinctness from prior routes; implications

The preceding d09c88e result perturbed marginal residue counts and could pack high marks into abstract rows, but did not realize any of the conditional low-prime moments on those rows. Prior finite inner lifts such as 03e06fa realized finitely many low marks and tested mandatory residual constraints on selected I-rows; they were not full partitions satisfying the factorial hierarchy on both selected and complementary rows. Here the low mark process is explicit all the way to zero; all BV identities and row log constraints are simultaneous. The density D_K is deliberately diffuse over a much wider sector than the prior constant-density I-strip candidate, so this is an obstruction to the specified **Ω interface**, not a claimed feasible optimum for the I-strip deficit optimization of Mur II. A solver attempting to exclude Ω saturation by merely replacing all finite BV moment cones by their full hierarchy would still have this feasible row law.

The construction contains *no actual integers N−ell*, no fixed common arithmetic prime labels, no fixed-height congruence/CRT support or distribution across N; it cannot refute Ω as an arithmetic statement or certify a counterexample to Goldbach. Nor does it automatically preserve a high-prime conditional marked sieve inequality that uses moduli above the restricted factorial simplex. Separating this law requires some constraint outside the explicitly listed interface. Candidate first tests: a positive lower mass of a high pair with both marks below K−1 (the model has none), a positive fraction of entirely low rows (the model has none), or a nontrivial upper bound for the mandatory T-distribution on [K−1,1]. Whether such a new bound closes Ω rather than merely excludes this one law remains open. The actual fixed-N residue N mod q and incidence conditions remain the first arithmetic lock. No reuse of a fixed-a transfer theorem; no new analytic distribution claim.

## 5. Verification

The proof and inequalities (1)–(4) are exact. Companion Python script independently tests the elementary rational margins and seeded finite-stick simulations of first moments, pair density and conditional cofactor observables; simulations are diagnostics only. Lean/lake not executable in this environment. No effective P0; no proof of Ω, Mur II or Goldbach. No paid API invocation, rerun, main change or campaign budget alteration in this lane.
