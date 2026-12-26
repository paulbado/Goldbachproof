# Mur II: integral two-incidence transport with exact per-prime cardinalities and the saturated prime mass

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / actual joint label–modulus information
- **Status:** proved for a specified relaxation, not for genuine congruences. An obstruction to deducing the rough-composite correction solely from low-divisor densities, exact individual modulus cardinalities, integral incidences, a row product bound, and the aggregate saturated prime mass.
- **Assumptions:** PNT, classical zero-free-region Möbius estimate (hence odd Liouville cancellation, derived in #116 §1), standard fixed-k divisor bound tau_k(n)=n^{o(1)}. No FA/F or generalized Elliott–Halberstam input is needed for the construction.
- **Dependencies:** [#116](https://github.com/paulbado/Goldbachproof/pull/116) (head 6d061e540f94d4d9980f8970b48c003a4c0f3a88), especially its divisor-preserving transport and parity construction; [#115](https://github.com/paulbado/Goldbachproof/pull/115) §2 for the rough triple-label PNT coefficient and its conditional correction target. [distribution-profile.md §1](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md) gives the actual trivial prime mass ceiling (K−1/2+o(1))P. For the analytic input see Montgomery–Vaughan, *Multiplicative Number Theory I: Classical Theory*, Theorem 11.4 and Exercise 11.3.7 (modulus 1); odd Liouville cancellation is obtained as in #116 by the convolution with square divisors and restriction to odd integers. The probabilistic argument here is only a finite rounding existence proof of a non-arithmetic countermodel, not a probabilistic argument for Goldbach.

## Statement

Let P→∞ through primes, L=log P, tau=1/100000, K_*=1.667. Take any even N in P^(5/3)<=N<=P^K_* and set K=log N/L. Retain the full dyads (Q,2Q], Q=P/2^j, inside [P^(.5+tau),P^(1−tau)], as in #115/#116. Put

    t=log Q/L,
    lambda(t)=max((14−K_*−10t)/14, 1−K_*/6−t/2)−1/2000,
    D_Q=P^lambda(t), u(t)=2 lambda(t)/7,
    w_Q=sum_{Q<q<=2Q prime} log(q)/q.

There exists a **zero-one incidence matrix** I(ell,q), on the actual odd integers 3<=ell<=P and actual primes q in retained dyads, satisfying simultaneously:

(A) Every label has at most TWO incident q, with their product <=P^(5/3−tau) (in particular <=N−ell for large P).

(B) For EVERY retained q,

    sum_ell I(ell,q) = # {odd ell in [3,P] : q | N−ell}.

This is the exact cardinality of the actual q column at the given N, not merely its expected size.

(C) Writing A_Q(ell)=sum_{q∈(Q,2Q]} log(q) I(ell,q), for every fixed integer k>=1 and A>0,

    sum_Q sum_{d<=D_Q, d odd} tau_k(d)
        |sum_{d|ell} A_Q(ell) − P w_Q/(2d)| = o(P/L^A).

Thus even the complete absolute, divisor-weighted remainders through the specified profile are tiny, uniformly in N. This includes nonsquarefree divisors, so is stronger than the bounded-coefficient signed remainder data of the proposed FA/F sieve.

(D) The prime mass matches the **saturated** actual bad-height budget:

    sum_Q sum_{ell prime} A_Q(ell) = (K−1/2+o(1)) P.

(E) Nevertheless the rough two-/three-prime label correction of #115 satisfies

    sum_Q sum_{Omega(ell)∈{2,3}, least prime factor(ell)>P^u(t)}
                    A_Q(ell) < 1.63 P.

This is below 1.94 P, the sufficient correction in #115. The model does not contradict the *trivial* ceiling on the actual prime mass: (D) was deliberately tuned to it. Compared with #116 we replace real weights by distinct atomic incidences, require the entire row product bound (and at most two large prime factors), impose the exact cardinality of every individual q column, and match the saturation condition rather than using an excessively large prime incidence. All these additional constraints still permit a deficit of more than .31 P in the required correction.

**Crucial limitation:** I(ell,q)=1 need NOT imply q | N−ell. In particular the positions of the labels within a q column need not form the arithmetic progression of spacing 2q. The construction omits the small-prime factors of actual rows N−ell and their joint relations with the q incidence. It is not a counterexample to any arithmetical Goldbach/Williamson statement or to the real pointwise lower bound proposed in #115.

## Proof or derivation

### 1. Continuous precursor with the correct saturated prime mass

Use the #116 nonnegative parity background B_Q(ell)=w_Q(1−Lio(ell)), where Lio(ell)=(-1)^Omega(ell). Select j divisible by 3 and t∈S=[.56,.77] (a SINGLE strip, different from #116); use alpha(t)=lambda(t)+.005 and M=floor(P^alpha(t)). On selected dyads form T_Q by transporting auxiliary weights (P/M)w_Q(1−Lio(n)) on odd n<=M as in #116:

* each prime n>D_Q distributes its mass equally to primes ell∈(M,P];
* every other nonzero n (thus odd Omega(n)) distributes its mass equally to products ell=n r, r prime in (M,P/n].

Here 1/3<alpha(.77)=.341666...<=alpha(t)<=alpha(.56)=.485428...<1/2, so PNT supplies nonempty destination sets uniformly. Divisibility by every odd d<=D_Q is unchanged by either transport. Every transported composite label has EVEN Omega, and its largest prime r uniquely determines n=ell/r across all these dyads.

For either B or T, the proof in #116 §§1–2 gives the divisor remainder uniformly bounded by

    O(w_Q [P/Y + (P/d) exp(−c sqrt(L))]),

where Y=P for B and Y=M for T. In detail use Lio(n)=sum_{s²|n} μ(n/s²), split s at x^(1/4) in its summatory function, and for odd d use complete multiplicativity and odd summation. Since Y/d grows as a positive fixed power, the displayed c>0 is uniform. Summing with tau_k(d) up to D_Q costs O(P D_Q/Y L^(k−1) + P L^k exp(−c sqrt L)), uniformly o(P/L^A) for each A. The total mass (d=1) can therefore be normalized to exactly P w_Q/2 with multiplier 1+o(L^(-A)) for every A. The normalization does not change the claimed absolute divisor accuracy, since the sum of tau_k(d)/d is O(L^k). Use normalized B and T below.

Consider using B on all dyads, or T on selected dyads and B elsewhere. The two total prime masses divided by P tend respectively to

    b0=1−4tau,
    b1=1−4tau + (1/3) integral_S (2/alpha(t)−2) dt.

For T the total prime mass comes exactly from initial primes in (D_Q,M], giving (2/alpha(t)+o(1)) w_Q P/L. For B it is (2+o(1))w_Q P/L. Every-third-dyad log mesh gives the factor 1/3. The companion certifies 1.20<b1<1.205; b0<1. Hence for all sufficiently large P and every K in the band there is a convex mixing weight theta in [0,1] on selected dyads (B replaced by (1−theta)B+theta T) for which the total prime mass is EXACTLY (K−1/2)P. Moreover theta>.81 eventually, since (7/6−1)/(.205)>.81 with strict room. The limiting estimates are uniform; the normalization has o(1) effects. Let a_Q(ell) be these mixed real weights, with exact total P w_Q/2 and the full divisor data.

### 2. Why these fractional marginals admit at most two distinct prime atoms

For each label and individual q in dyad Q prescribe inclusion probability

    p_{ell,q}=a_Q(ell)/(w_Q q).

Then sum_{q∈Q} log(q) p_{ell,q}=a_Q(ell), and the expected column cardinality is exactly P/(2q). We now verify that these marginals can be realized by random choices with the deterministic product bound (A), independently between labels.

**Odd-Omega composites, and all prime labels.** Divide the retained primes into a low group q<=P^(2/3) and a high group q>P^(2/3); allow at most ONE atom in each group. The product is then <=P^(5/3−tau) since the retained q are <=P^(1−tau). Odd-Omega composites have only background weight and total inclusion probabilities at most 2 log(4/3)+o(1) and 2 log(3/2)+o(1) respectively, both <1. Every prime label has normalized a_Q(ell)/w_Q <=2+o(1) off S-selected dyads and <=2/alpha(t)+o(1) on them: T's per-prime mass is uniform over primes >M and zero at other primes. The mixed mass is bounded by the larger of these two upper bounds. Sum 1/q on a dyad = w_Q/(tL)(1+O(1/L)), uniformly. The dyad intersecting P^(2/3) has O(1/L) contribution to the two group sums, and all other full cells give the Riemann sums. The slot bounds, conservatively extending through the endpoint strips, are

    low <= 2 log(4/3) + (1/3) integral_.56^(2/3) (2/alpha(t)−2) dt/t + o(1) < .73,
    high <= 2 log(3/2) + (1/3) integral_(2/3)^.77 (2/alpha(t)−2) dt/t + o(1) < .98.

These bounds certify that each slot is feasible. For each slot choose q with the indicated probabilities (or no q with the remaining probability); use independent choices for the two slots.

**Even-Omega composites.** These get only transported mass, so all candidates satisfy q<=2P^.77 and any two have product <=4P^1.54<P^(5/3−tau) eventually. For a fixed composite label the possible n=ell/r is unique, as r is strictly larger than n. In its eligible dyads M>=n, the per-label mass after normalization is at most

    (2+o(1)) w_Q (n/M) log(P/n)

by PNT, uniformly: pi(P/n)−pi(M)~(P/n)/log(P/n), because M²/P is uniformly polynomially small. Put v=log n/L. The total inclusion probability in a dyad is at most (2+o(1)) w_Q (n/M)(1−v)/t. For the increasing sequence of eligible M the ratio of consecutive values is eventually >=31/11, because selected j differ by at least 3 and the absolute profile slope >=1/2. Thus sum n/M<=31/20. Also

    (1−alpha(t))/t < .92 on S.

On each of the two affine branches it is decreasing, so the companion checks the left edge and crossing. The extra term in (1−v)/t, namely (alpha(t)−v)/t, when multiplied by n/M and summed, is o(1) uniformly: for alpha−v<=L^(-1/2) use the geometric sum; otherwise n/M<=2 exp(−sqrt L) and there are O(L) dyads. Since w_Q<=.694 eventually, the sum of all prescribed probabilities on this label is at most

    2*.694*.92*(31/20)+o(1) < 2.

Each individual p_{ell,q} lies in [0,1] for large P (the mass divided by w_Q is O(L) and q>=P^(.5+tau)). To draw distinct primes without replacement with these inclusion probabilities, lay disjoint half-open intervals of lengths p_{ell,q} consecutively in [0,2). Choose U uniformly in [0,1). Include q iff its interval contains U or U+1. Each interval has length <=1 so cannot contain both; by translation its inclusion probability is its length. There are at most two atoms. This completes the row feasibility proof; empty even-Omega rows are allowed.

### 3. Simultaneously realize all low-divisor data and the two mass budgets

Draw independently between labels using §2. For a dyad and odd d<=D_Q let R_Q(d) be the difference between the resulting log-weight on labels divisible by d and its mean. Each label contributes an independent random variable in [0,2L]. Its variance is at most 2L times its mean. The mean summed over d-divisible labels is O(P/d) uniformly by §1. Consequently

    E |R_Q(d)| <= (O(PL/d))^(1/2),
    E sum_Q sum_{d<=D_Q, d odd}|R_Q(d)|
        << L^(3/2) P^(1/2) max_Q D_Q^(1/2).

The max exponent lambda(t) is <=.524, so the expectation is O(P^.78) eventually. Markov gives sum|R_Q(d)|<=P^.80 with probability tending to 1. For any fixed k, max_{d<=P} tau_k(d)=P^{o(1)}, so this single event controls the sum with tau_k weights to power-saving accuracy for every fixed k. Together with the deterministic precursor estimate, it gives (C) before exact column repair.

For prime and rough composite mass the same independence and bound 2L per row apply to the total contributions across all dyads. Their expectations are O(P) by §1 and the triple coefficient below. Hence variances O(PL), and both differ from the means by at most P^.8 with probability tending to 1. Prime mass already has the exact requested mean by mixing.

The rough composite expectation from B is wholly on triples, not semiprimes, by Liouville parity. For T it can come only from initial prime n<=D_Q (giving Omega=2); that total is <=(2P/M)w_Q pi(D_Q)=o(P/L^A) for any fixed A. Let

    b3(u)=(1/3) integral_u^(1−2u) log((1−v−u)/u)/(v(1−v)) dv.

By #115 §2, PNT gives (P/L)(b3(u)+o(1)) such actual rough triple labels uniformly on the compact cutoff range; repeats are negligible. Thus the precursor normalized correction is at most

    2 integral_.5^1 b3(u(t)) dt − (2*.81/3) integral_S b3(u(t)) dt + o(1).

We used theta>.81 and generously extended the first integral to the full [.5,1]. The companion gives an upper bound <1.63, by rational left/right rectangles and upper/lower log bounds. The outer integrand is increasing, because the ordered prime-exponent simplex expands as u decreases; the inner cell bounds are as in #115 and #116. Hence (D),(E) hold with strict asymptotic margin before repair.

### 4. Make every q column exactly the actual size

Let c_q be the sampled cardinality and m_q the actual cardinality of odd ell in [3,P] satisfying q|N−ell. The latter differs from P/(2q) by at most 2 (an odd arithmetic progression of spacing 2q). Independence between labels gives Var(c_q)<=P/(2q), since each entry is a Bernoulli variable. Therefore

    E sum_q |c_q−m_q| <= sum_q (sqrt(P/(2q))+2)
                         << P^(1−tau/2).

For the bound we can even sum over ALL positive integers q<=P^(1−tau). Markov gives a total discrepancy <=P^(1−tau/4) with probability tending to 1, uniformly in N. This needs the fixed omitted top power strip; we do not extrapolate to tau(P) vanishing.

There are >=(1/4+o(1))P odd-Omega labels excluding primes by Liouville cancellation and PNT. Such composites get only background mass with the two inclusion slot probabilities <=.58 and <=.82 eventually. Our independent slot choices thus leave each unused with probability >=.42*.18; independence between labels and Chebyshev give at least P/100 completely unused labels with probability tending to 1. The small discrepancy event, this empty-row event, and the events of §3 hold simultaneously with probability tending to 1. Choose one outcome (existential, not a statement about an actual N).

In each surplus column delete arbitrary incident entries to reach m_q. In every deficit column insert the missing number of entries using distinct originally unused labels; use a fresh label for every insertion across ALL columns. There are enough such labels since P^(1−tau/4)=o(P). The row capacity and distinctness constraints remain true, because inserting into an unused label gives a singleton with q<=P. The column cardinalities are now exactly m_q. Prime and composite masses change by at most L P^(1−tau/4)=o(P). For the weighted divisor data, one edit on label ell changes the sum over d by at most

    log q sum_{d|ell} tau_k(d) = log q tau_(k+1)(ell) <= L P^{o(1)}

for fixed k. Across all edits this is power-saving, hence o(P/L^A) for every fixed A. This proves (A)–(E). Uniformity in N follows from the uniform PNT estimates, uniform mixing margins for K and the uniform O(1) column-target discrepancy. The asymptotic quantifiers require no effective P threshold.

## First unsupported estimate / gaps

The absence of actual residue coupling remains decisive. Cardinalities and row products are exact, and even total prime log mass is saturated, but individual column labels have no required spacing 2q, no common residue N mod q, and the full factorization of N−ell is not required. Consequently this result does not give a real exceptional height nor refute Ω. The model shows that simply adding atomicity, cardinality constraints and the row product ceiling to the full marginal sieve profile cannot force the desired correction. An actual incidence-sensitive estimate (e.g. controlling the least factor and complementary factor of ell jointly with the common translated residue N mod q) is still needed to exclude it. No further inference from approximate or typical arithmetic to all N is justified.

The earlier #116 allowed arbitrary nonnegative masses and a prime coefficient above the actual saturation ceiling; this draft fixes both limitations for the relaxation. The probability argument certifies existence of artificial matrices; it is not an argument for arithmetic randomness. The companion verifies all scalar margins by rational arithmetic, exact finite inclusion probabilities for the interval construction, and a small exact column-repair example preserving the two-atom product bound. Finite tests do not realize the asymptotic construction. Lean/Lake unavailable. No paid API calls/reruns; no modification of main.

## Quantitative gain (or quantified obstruction)

The conditional #115 target is 1.94P; the present model produces <1.63P while satisfying the actual saturated prime mass asymptotically, having at most two distinct prime incidences per label with product <=P^(5/3), and matching every real q-column cardinality exactly. Thus four explicit pieces of geometry absent from #116 do not, even together with arbitrarily strong log-saving absolute divisor densities, enforce the correction. This deficit is at least .31P. This is an arithmetic-profile-specific rounding obstruction, not a claim of novelty for basic parity or interval rounding.

## Next action

Retain actual progression positions within each column, or derive a signed two-factor residue correlation over the real q-columns beyond the above constraints. In particular a true estimate must see more than the divisor statistics and the row/column capacities of the incidence matrix; one useful test is whether it distinguishes the shifted product equation p_1 p_2 + q b=N (or p_1 p_2 p_3+q b=N) at a fixed N from the table constructed here. No unchanged-level Buchstab or parity-blind relaxation is reused as a closure. The original Lemma Ω and complementary bands/effectivity remain open.
