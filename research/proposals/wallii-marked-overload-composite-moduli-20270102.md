# Mur II — marked low-cofactor overload beyond the two-thirds boundary

- **Author (lane):** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, 13 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Research PR #121 source 778bec841c8a00008e13bce86cd096621d59171b.
- **Task ID:** issue #1 / actual all-row smoothness, large composite moduli and marked residual overload.
- **Status:** new uniform necessary asymptotic constraints on a hypothetical actual BadFamily, with exact finite transfer to distinct arithmetic composite moduli. Analytic inputs are previous paper derivations, not independently Lean-certified. No H++, no prime AP result at the new composite moduli, no effective P0, no Goldbach/Mur II/Ω closure.
- **Assumptions/dependencies:** wallii-all-owner-overload-localization-20270102.md (cycle 12, commit 38569b247e3a2e144d41bf8b342fcb0d73442776), wallii-internal-peeling-core-20270102.md §§2,5 (near-full polylog core), wallii-unweighted-reciprocal-terminal-20270102.md §6 (first-power log-mass through sqrt(P/2), repeated-power mass o(P)); wallii-full-high-bathtub-20261231.md §A only (full-high product cofactor bound, no use of §B H++ or §C); janossy-sieve-shift-20261231.md §A at 684e5e00edcd5842667636b36d8ff0427ee56bad (arbitrary-subset BV switch including the exact modulus vd even if gcd(v,d)>1), janossy-harmonic-transfer-20261231.md §1 at 37d1b130aa6e6f94457ca700e03f39eeddb01f36 (uniform harmonic cumulative starting at 1). Ordinary PNT/Mertens and classical maximum-reduced-residue BV and BT.
- **Primary-source audit:** H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), Thm 2 (1.10), p.121, proof §§3–6, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; R. C. Vaughan, *The Bombieri–Vinogradov theorem*, §1 equations (1)–(4) and Thm 1, https://personal.science.psu.edu/rcv4/Bombieri.pdf . Both primary PDFs reopened this cycle. BT needs coprime residue and interval length greater than modulus, as checked below. BV is used ONLY in the previous low mass and switched sieve at ordinary level sqrt(P)/L^B (maximum reduced residue; prime count by (4)), never at the new D>P^.668. No interpretation of fixed-shift Hughes as uniform mobile-target theorem. Selberg-switch source and singular normalization proofs reopened at the pinned research SHA; not certified anew by model agreement.

## Statement

Let P tend to infinity through primes, N even, K=log_P N in [5/3,42/25], L=log P, m=pi(P)-1. Let I be the odd prime labels <=P. A BadFamily here means every N-i (i in I) has all prime factors strictly below P. On the previously established near-full internally peeled core C, |C|=(1-o(1))m, all prime powers <=U=P/L^5, every such power has at least floor(L^3) other internal owners. Write, for a high q>sqrt(P) dividing some N-i, i in C,

    n_q = #{j in C : q | N-j}, x_q=q n_q/m, t_q=log q/L,
    v_i = (N-i)/(product_(q>sqrt(P), q|N-i) q).

The high prime exponents are one because q^2>P>U. Thus v_i contains exactly the low prime powers (bases <=sqrt(P)). Put c=51/50, h=2/3, beta=1/500, gamma=1/2000000.

For every sufficiently large actual BF, uniformly in the sector:

1. The weighted positive overload restricted to ACTUAL marked incidences (i,q) with
       i in C, q>P^h, q|N-i, x_q>c,
       v_i>P^beta and v_i has a prime factor r>P^gamma
   is at least .0018 m, with incidence weight t_q(1-c/x_q).
2. At least .00044 P^(2/3) distinct q>P^(2/3) are overfull (n_q>1.02m/q) and bear at least one such marked row.
3. Select a canonical divisor d_i of each marked v_i: multiply its prime factors in decreasing order, with multiplicities, stopping at first product >P^beta. Then d_i<=P^(.502), all its prime factors <=sqrt(P), and its largest prime r>P^gamma. The selected moduli D=q d_i are genuine divisors of N-i and have unique largest prime q. There are at least .0035 P^(2/3+1/500)/L distinct such composite moduli D. Every D>P^(2/3+1/500) (exponent .668666...), and every D has a marked prime base in (P^gamma,sqrt(P)] in addition to its overfull high prime. This is a simultaneous constraint, not separate marginal counts of q and low divisors.

## Proof or derivation

### A. Localize the global debit past 2/3, with a sharper rational log bound

As in cycle 12, exact normalized total high log mass and reciprocal charge satisfy

    T=Σ_active t_q n_q >= (K-.5-o(1))m,
    V=Σ_active t_q n_q/x_q=mΣ_active t_q/q <= (.5+o(1))m.

The first follows from unique factorization, near-full C, log(N-i)=(K-o(1))L and low-factor log mass <=(.5+o(1))mL. The low-mass cutoff sqrt(P/2) in the earlier proof may be extended to sqrt(P): the first-power residual strip costs o(mL) by BT and Mertens, all proper powers with low prime base cost o(mL) uniformly as before. The second follows from weighted Mertens. No repeated high powers occur in C. Therefore A_c=Σ_(i,q) t_q(1-c/x_q)_+ >= (197/300-o(1))m.

In every active q fiber q does not divide N (otherwise only prime label q itself is possible, incompatible with internal robustness). MV BT yields n_q<=2P/((q-1)log(P/q)): take interval from 1 to P, length P-1>q for q<=U; enlarge P-1 to P since y/log(y/q) increases for y>eq. With m~P/L, weighted Mertens and uniform q>=sqrt(P) imply for any fixed h in (.5,1) and c<=2

    A_c(q<=P^h)/m <= ∫_.5^h (2/(1-t)-c) dt +o(1)
                 = -2log(2(1-h))-c(h-.5)+o(1).

Use the rigorous rational majorant J_j(u)=Σ_(k=1)^j u^k/k + u^(j+1)/((j+1)(1-u)) for -log(1-u), 0<=u<1, from the power series and 1/k<=1/(j+1) on the tail. At h=2/3, choose j=16 and u=1/3. The resulting debit past 2/3 is bounded below by

    A_c(q>P^h)/m >= 197/300 + c/6 - 2 J_16(1/3) - o(1)
                  > .0157364504 - o(1).

The old quadratic-tail bound was sufficient only for a smaller localization. This improved numerical localization is not the main new condition; the next mark deletion is essential.

### B. Remove small low parts and ultra-small low prime bases

For v_i defined above, the full-high cofactor switch §A in wallii-full-high-bathtub applies to arbitrary subsets of rows, with no assumption that exactly two high factors occur. Indeed each ell,v specifies a unique quotient free of primes <=sqrt(P); the same positivity square after fixing v works for any product of distinct high primes, including triples. The switched proof in janossy-sieve-shift §A uses z_v=floor((sqrt(P)/(v L^B))^(1/2)), so every unfolded modulus vd<=sqrt(P)/L^B; even gcd(v,d)>1 causes no error because d divides (N-ell)/v exactly when ell=N mod vd. The harmonic normalization is uniform including v=1. Thus the fraction of all labels with full-high residual v_i<=P^beta (including v_i=1) is bounded uniformly by

    ∫_0^beta 2/(.5-w) dw + o(1) = -2log(1-2beta)+o(1).

No H++ input is used anywhere in this argument. Since sum of t_q along one actual row <=K<=42/25, its positive overload among any subset of q is <=42/25. Deleting all rows with v_i<=P^beta costs at most (84/25)J_4(2beta)m+o(m) <(.013466951896+o(1))m.

For remaining rows with v_i>P^beta but all prime bases of v_i<=P^gamma, each consumes > beta L of low-prime-power log mass at bases <=P^gamma. The total such log mass over all I is <=(gamma+o(1))mL: for first powers apply ordinary prime-count BV up to P^gamma (gamma fixed <1/2), with maximal errors weighted by log q, and weighted Mertens sum log q/(q-1)=(gamma+o(1))L. q|N incurs O(log N) since only prime q itself can own it. For proper powers use the prior repeated-power o(mL) argument uniformly (BT for small powers, interval packing for larger powers, count O(sqrt(N)log N)=o(P/L) of relevant large powers, and summable repeated-power tail); no new assumption about joint residue classes. Therefore this second deletion costs at most (42/25)(gamma/beta)m+o(m)=.00042m+o(m).

After both deletions the precise rational margin is

    197/300+c/6-2 J_16(1/3)-(84/25)J_4(1/250)
                -(42/25)(gamma/beta) > .0018494985 > .0018.

It follows that the remaining marked positive overload is at least .0018m for all sufficiently large hypothetical BF, uniformly. Rows removed by the two tests are explicitly defined on actual factorizations; no independence or averaging N.

### C. Transfer to high primes and large composite moduli

One q>P^h contributes at most t_q n_q<= (2h/(1-h)+o(1))P^(1-h)/L = (4+o(1))P^(1/3)/L. Indeed t/[q(1-t)] is decreasing on [P^h,U] for large P: logarithmic derivative w.r.t. log q equals -1+1/log q+1/log(P/q)<0 since log(P/q)>=5 log L. Dividing the strict lower debit by this maximum proves statement 2 (.0018/4=.00045, choose .00044 with margin).

For each marked incidence use the same deterministic d_i for all q dividing that row. The largest low r>P^gamma is included first and all selected low factors <=sqrt(P); before the last multiplication the product is <=P^beta, proving P^beta<d_i<=P^(beta+.5). Hence D=qd_i has unique largest prime q>P^h, and D|N-i. Each D can be selected at most once for each row (unique largest prime), and two different odd labels i,j assigned D satisfy 2D|i-j since D odd. Its total incidence multiplicity is thus <=1+(P-3)/(2D)<=1+P^(1-h-beta)/2. The finite weighted sum of incidences is bounded by the number of incidences because t_q(1-c/x_q)<=1. Consequently the number of distinct marked D is at least .0018m/(1+P^(1-h-beta)/2), asymptotically (.0036-o(1))P^(h+beta)/L; retain .0035. No CRT equidistribution or smooth-number progression theorem used. This exact finite combinatorial transfer is Lean-friendly via an odd-fiber counting lemma and injectivity of largest prime selection.

## First unsupported estimate / gaps

A pointwise uniform upper bound, contradicting (1) or (3) **on the actual near-full smooth core**, remains absent. Unlike ordinary row wedges, these moduli carry a conditional overfull high factor and a genuine marked low part of their center. Their abundance is necessary only for an actual BF, not a general upper bound on ordinary arithmetic configurations. There is no lower bound D<P: selected moduli may exceed P (then their incidence is private), and even D<=P may be outside standard BV. This cannot yet replace the balanced large-modulus/residue estimate, and no result for Lemma Ω is asserted. Asymptotic analytic inputs in the research chain must remain paper dependencies; this note alone does not verify them in Lean or provide effective P0.

## Quantitative gain (or quantified obstruction)

New marked q threshold strictly beyond P^(2/3) and new composite moduli exponent 2/3+.002. The count lower bound .0035 P^(.668666...)/L counts DISTINCT genuine arithmetic moduli with BOTH marks. The prior overload bound counted high q alone, not such joint low-cofactor marked moduli. Pure counting of these D cannot imply contradiction by itself: the unrestricted family of products qd in this range can be much larger. Next seek an upper bound respecting the common height and near-full smooth core. No paid calls or workflow changes.

## Next action and diagnostics

Companion exact-checker tests the rational tail constants, finite modulus map and odd packing on actual prime labels across ordinary heights; these do not establish asymptotic analytic inputs and do not certify existence of BF. Lean not locally executable in this session. For Lean-first transfer add lemma: with finite distinct odd labels indexed by incidences, deterministic low divisor d(i), high prime q uniquely recoverable from D=qd(i), and weight <=1, the total weight is at most (#D)*(1+P/(2 min D)). This is not the same as a signed dispersion inequality. No new CI run or commit from this lane; coordinator integrates into existing PR121.

Exact checker completed successfully: all rational strict margins passed; 100 actual-prime-label systems at P=101,251,503,1009,2003 and 4,276 marked modulus incidences (relaxed finite cutoffs, no claim of BF) satisfied the largest-prime projection, divisibility, distinctness and even-spacing tests. Numerically the exact rational certified lower margin is .001849498518509369.
