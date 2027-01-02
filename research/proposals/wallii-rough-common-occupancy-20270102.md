# Mur II — normalized common low-divisor cohorts on marked actual high overload

- **Author/lane:** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, 14 UTC.
- **Source:** PR #121 head 88caf3ec12a3368830a7a05f2228fd4f91d2204a; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Extends cycle 13 `research/proposals/wallii-marked-overload-composite-moduli-20270102.md` on that head.
- **Task:** Issue #1 / Mur II actual marked cofactor overload; couple high prime and low divisor via a simultaneous occupancy threshold, not a count of generic wedges.
- **Status:** New necessary uniform asymptotic condition on a hypothetical actual BadFamily, conditional on paper dependencies listed below. Exact elementary finite transfer and constants checked by companion Python script. No closure of Mur II, Lemma Ω or Goldbach; no high modulus equidistribution theorem or effective P0; not Lean-certified.
- **Dependencies:** previous polylog near-full core: `wallii-internal-peeling-core-20270102.md` §§2,5 and `wallii-unweighted-reciprocal-terminal-20270102.md` §6. Cycle 13 marked overload note §§A–C; in particular its ordinary-level low log-mass estimate for every fixed exponent <1/2 (including repeated low prime powers) and full-high cofactor switch from `wallii-full-high-bathtub-20261231.md` §A only. No H++ dependence; no assumption of exactly two high factors. All assertions are along hypothetical BF and uniform in the compact K sector.
- **Bibliographic lane:** Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Thm 2 (1.10), p.121, and Vaughan, *The Bombieri–Vinogradov theorem*, §1/Thm 1: same source locations and precise application as cycle 13; the new argument does not invoke either at the marked composite moduli. F. Mertens, *Ein Beitrag zur analytischen Zahlentheorie*, J. Reine Angew. Math. 78 (1874), 46–62, DOI 10.1515/crll.1874.78.46, bibliographic record https://doi.org/10.1515/crll.1874.78.46. Original article full proof not reopened here; we need only the weighted Mertens estimate already used in cycle 13 and derive the finite-prime Euler-product budget below. Distinction from generic mixed wedge counts: the new occupancy threshold is simultaneously required for every divisor of a marked low product, with a finite total deletion budget.

## 1. Exact statement

Let P tend to infinity through primes; N even, K=log_P N ∈ [5/3,42/25], L=log P, I the odd prime labels ≤P and m=|I|. Suppose every N-i, i∈I, has all prime factors strictly below P. Start with the prior near-full core C0, all its prime powers ≤ U=P/L^5. Choose fixed rational parameters

    c=51/50, h=2/3,
    gamma=1/10^8, kappa=2/10^13,
    beta0=21/10000, sigma=1/20000,
    beta=beta0−sigma=41/20000.

There is a subcore C⊂C0 with

    |C| ≥ (1−10^−5−o(1))m

having the following simultaneous properties. Denote n_e=|{i∈C:e | N−i}|. Every supported prime power has n_e>floor(L^3). Every supported integer d>1 with d≤P^(beta+1/2), all prime bases in (P^gamma,sqrt P], satisfies

    n_d > kappa m/d.

Write x_q=q n_q/m and t_q=log q/L for q>sqrt P. For at least .0012m total positive overload weight

    w(i,q)=t_q(1−c/x_q)>0

on actual incidences i∈C, q|N−i, q>P^h, there exists a canonical low divisor d_i with

    P^beta < d_i ≤ P^(beta+1/2),
    every prime base p|d_i satisfies P^gamma<p≤sqrt P,
    x_q>1.02,                 y_(d_i):=d_i n_(d_i)/m>kappa.

For each such marked q,d_i, their common owners have size n_(q d_i), and their two exclusive cohorts are almost full uniformly:

    n_(q d_i) = o(n_q),     n_(q d_i) = o(n_(d_i)).
    n_q−n_(q d_i) ≥ (1−o(1)) c m/q,
    n_(d_i)−n_(q d_i) ≥ (1−o(1)) kappa m/d_i.

The two cohorts consist of genuine prime labels from the SAME hypothetical smooth family C, with the center i in their intersection. For every divisor e>1 of d_i, n_e>kappa m/e also holds simultaneously. In particular this is common ownership of the whole low product, not merely separate witnesses for each prime dividing it. There are >.00029 P^(2/3) distinct marked q and >.0023 P^(2/3+.00205)/L distinct marked products D=q d_i; all D are genuine divisors, with unique high prime q. For each such distinct product,

    D (n_q−n_D)(n_d−n_D)/m² ≥ (1−o(1)) c kappa.

This normalized positive product is new relative to the cycle 13 result (which did not constrain common low-divisor multiplicity). Constants are small but strictly fixed as P→∞. The core is not claimed to be 1−o(1) full after the new peel; its explicit constant loss is charged below.

## 2. Proof: normalize all low-product occupancies by harmonic-budget peeling

Let S={primes p:P^gamma<p≤sqrt P}. Let B be the finite set of integers d>1, d≤P^(beta+1/2), composed of primes in S (multiplicities allowed). For any subset A of C0, if a modulus d∈B has current nonzero number of owners ≤floor(kappa m/d), delete all these owners. Also apply the old prime-power deletion rule simultaneously: for each prime power e≤U, if 0<n_e(A)≤floor(L^3), delete its owners. Iterate until no rule applies. Each deletion removes ≥1 label, and each rule can trigger at most once since then the respective owner set is empty forever. Order arbitrary. Total losses at most

    floor(L^3) U + sum_(d∈B) floor(kappa m/d)
     ≤ o(m) + kappa m sum_(d∈B) 1/d.

Here |{prime powers≤U}|≤U and L^3 U/m = O(1/L). Note that old prime-power support upper bound U is inherited from C0. No new primality or divisor distribution argument is needed. For a finite set S, the reciprocal sum over all positive S-smooth integers (including 1), unbounded in size, equals prod_(p∈S) (1−1/p)^−1 by unique factorization and positive geometric series. Weighted Mertens plus partial summation gives

    sum_(P^gamma<p≤P^1/2) 1/p = log((1/2)/gamma)+o(1).

For completeness, taking A(x)=sum_(p≤x)(log p)/p=log x+O(1), the boundary difference A(y)/log y−A(x)/log x is O(1/log x); the integral of A(t)/(t(log t)^2) from x to y is log(log y/log x)+O(1/log x). Set x=P^gamma,y=sqrt P. Replacing A(x)=log x+O(1) by A(x)=(1+o(1))log x also suffices with gamma fixed. Since sum_(p>P^gamma) 1/p²=o(1), expanding log(1−1/p)^−1 gives

    sum_(d∈B) 1/d ≤ prod_(p∈S)(1−1/p)^−1
                    = (1/(2 gamma))(1+o(1)).

The reciprocal cost of simultaneously requiring common occupancy for all these rough products is therefore ≤kappa m/(2gamma)+o(m)=10^−5m+o(m). This finite peeling principle would fail with constant threshold across *all* d≤P^(.50205), whose harmonic sum grows ∼.50205 log P. The restriction to fixed-exponent rough divisors isolates a constant budget; the next deletion step shows such divisors really occur in actual centers.

At termination each supported e≤U prime power and d∈B obeys its strict lower threshold. Every supported q is coprime to N: otherwise the only possible prime owner is q itself, conflicting with its prime-power threshold eventually. Every high q>sqrt P is simple, inherited from C0. Thus for every i∈C define

    v_i=(N−i)/prod_(q>sqrt P, q|N−i) q,
    v_i^small=prod_(p≤P^gamma) p^ord_p(v_i),
    v_i^rough=v_i/v_i^small.

The product v_i is all its low powers (bases ≤sqrt P).

## 3. Quantitative marking with the loss explicitly charged

The cycle 13 high prime mass proof on C0 transfers directly to C. Since log(N−i)=(K−o(1))L uniformly and the total low log mass over I is ≤(.5+o(1))mL, we have

    T=sum_(active q) t_q n_q ≥ (K−.5−K*10^−5−o(1))m,
    V=m sum_(active q) t_q/q ≤ (.5+o(1))m.

In particular A_c=sum_(i,q) t_q(1−c/x_q)_+ ≥(197/300−K*10^−5−o(1))m. The ordinary BT bound for q≤P^(2/3) remains valid (coprime residue, interval length >q), so cycle 13 localization gives

    A_c(q>P^h)/m ≥ 197/300 + c/6 −2 J_16(1/3) − K*10^−5 − o(1),

where J_j(u)=sum_(k=1)^j u^k/k + u^(j+1)/[(j+1)(1−u)] is the elementary upper bound for −log(1−u).

Delete all test rows with v_i≤P^beta0. Prior full-high BV switch (only ordinary level sqrt(P)/L^B) yields at most [−2log(1−2 beta0)+o(1)]m such rows overall, costing at most K times this fraction in overload. Independently delete all rows with v_i^small>P^sigma. Ordinary first-power BV at P^gamma and repeated-power o(mL) give log mass of these small factors ≤(gamma+o(1))mL over I; hence the second set of rows has size ≤(gamma/sigma+o(1))m. Each removed row carries ≤K high log mass and hence ≤K positive overload. All remaining marked rows have v_i^rough>P^(beta0−sigma)=P^beta. The rational lower margin is

    197/300+c/6−2 J_16(1/3)−(42/25)*10^−5
      −(84/25) J_6(2 beta0)−(42/25)*(gamma/sigma)
       > .0012419319 > .0012.

Here term K*10^−5 is the prior peel loss, not a removal of marked rows after calculating overload. No independence is presumed between the two later deletion tests. The lower bound uses a strict fixed margin to absorb all uniform o(1) errors. This also improves the product exponent from .002 to .00205 for the low divisor while imposing a new occupancy requirement (with weaker overall .0012 weight).

For each remaining row, greedily multiply the prime factors of v_i^rough in decreasing order until first exceeding P^beta. The output d_i has all bases in S, satisfies d_i≤P^(beta+1/2), and divides N−i. Thus d_i∈B is supported, as are all its divisors >1; apply the terminal rules. The high overload x_q>c is defined on this same final core C.

## 4. Finite transfer and exclusive cohorts

For D=q d_i, q>sqrt P and d_i has only low bases, so gcd(q,d_i)=1 and q is the unique largest prime. Its common ownership is exactly n_D using CRT (no distribution estimate). All labels are odd, q,d_i odd for large P, so different owners of D are separated by ≥2D. Consequently

    n_D ≤ 1+P/(2D).

This immediately gives, for every actual marked D,

    n_D/n_q < [q/m + P/(2d_i m)]/c
           = O(L^−4 + L/P^beta) = o(1),
    n_D/n_(d_i) < [d_i/m + P/(2q m)]/kappa
           = O_kappa(P^(beta−.5)L + P^(−h)L) = o(1).

Use q≤U, m∼P/L, d_i≤P^(beta+.5), d_i>P^beta. Constants independent of P,N; kappa fixed. Subtract intersection from each cohort to obtain the claimed exclusive lower bounds and multiply them for the normalized product inequality. Thus for a center i with D|N−i, the low owners j exclusive of q and high owners k exclusive of d_i are both plentiful in C in the normalized progression scale; they are disjoint sets of labels, distinct from i. This argument does not replace asymptotic by a finite check.

As in cycle 13 §C, one active q>P^(2/3) contributes at most t_q n_q≤(4+o(1))P^(1/3)/L by BT and monotonicity of t/[q(1−t)] on [P^h,U]. Divide .0012m by this maximum to obtain >.00029 P^(2/3) distinct q. Every incidence weight <1, and each selected D can appear at most once per row since q uniquely recovered. By odd packing its multiplicity ≤1+.5P^(1−h−beta). Thus >.0023 P^(h+beta)/L distinct D. No restriction D<P is needed.

## 5. First remaining lock, limitations, and next Lean target

Need an upper bound on **actual** marked q,d with simultaneously normalized (q n_q/m>1.02, d n_d/m>kappa) and positive center ownership, or on their disjoint exclusive cohorts, exploiting common smooth height N and the low rough factorization of the center. Generic wedge counting is insufficient; D may exceed P and its center may be private. The estimate n_D=o(min(n_q,n_d)) says nothing about n_D/(n_q n_d/m), so negative statistical dependence is NOT proved. In particular even an arbitrary ordinary prime-label system can satisfy some marked configurations; only their abundance with all-row smoothness and the analytically derived overload margin is necessary here. No claim these conditions themselves contradict BF. Need a new analytic upper on mixed high-prime/rough-divisor support (may target one-sided exceptional occupancy rather than a third moment). No result concerning Ω and no finite/asymptotic bridge beyond the stated conditional paper inputs.

Lean-first finite core target: for finite index set of labels A and finite moduli indexed by j with owner predicate R(j,i), if a supported owner set has cardinality ≤T(j), delete it. Prove the existence of C⊂A with every supported set cardinality >T(j) and |A\C|≤sum_j T(j), by strong induction on |A| or on not-yet-triggered rules. A second lemma for an odd positive composite q*d shows the intersection of owner sets is exactly the product owner set and n_(qd)≤1+floor((P−3)/(2qd)). Both are exact, no analytic estimates inserted as axioms. Lean execution is not claimed here. Companion checker `goldbach_arith14_check.py`: exact Fractions strict margins, 75 actual-prime-label systems on P∈{101,251,503,1009,2003} with nontrivial simultaneous deletion thresholds (3,583 labels cumulatively removed), 520 marked finite incidences; verifies terminal rule, finite deletion sum, divisibility, unique q, exact CRT intersection, odd packing, and exclusive owner sets. Cutoffs intentionally relaxed at finite P, not examples of actual BF and not a proof of any uniform analytic input.

No API/rerun calls, main change, or push from this lane.
