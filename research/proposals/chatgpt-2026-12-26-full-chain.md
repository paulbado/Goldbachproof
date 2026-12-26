# Mur II. Passing the full owner chain with more than .110 marked anchors

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, owner chain and joint deficits
- **Status:** proposal. This strengthens the control in #105. It excludes an approach to Wall II, not an actual bad family.
- **Assumptions:** PNT with the error from Fiori, Kadiri and Swidinsky, [Corollary 22 (43)](https://arxiv.org/pdf/2206.12557#page=13) as in #105. We derive the needed dual sampling estimate below.
- **Dependencies:** [#105 §§1–6 at 9779e79](https://github.com/paulbado/Goldbachproof/blob/9779e798dff07519bb1e67d7f4124e9aea5b3858/research/proposals/chatgpt-2026-12-26-rank-controls.md), [first_failure_rank_chain](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurIIBridge.lean) for the exact target only. No inference from the converse of that theorem.

## Statement

Use P, p, L, X, V, A from the linked note. Set

    D = ceil(L sqrt(P³/X)).

For every sufficiently large prime P and every block [X,2X] inside [P^(5/3),P^(7/4)], all but fewer than 2D odd prime indices j<=p have the following property. More than one percent of the even heights N in this block with N=j mod p satisfy **simultaneously**

    P divides no N-l with l an odd prime <=P,
    V(N)L/P > .399,        A(N)L/P > .110,
    for every prime 3<=q<P there exist odd primes l<=q and q<=r<P with r | N-l.    (C)

Here A counts the restricted grids from #105, with a prime axis and every cell marked by S>.2503. The last clause is the full conclusion of first_failure_rank_chain. The exceptional count is O(P^(2/3) log P) even at the lowest block. Its size is larger than the exception allowance for the adjacent tests alone.

## Proof or derivation

### 1. Missing a rectangle of owners

Take heights N=a+bt over an interval of n consecutive integers t. Take a nonempty set of primes r<=2Q, none dividing b. Take m distinct prime labels l, all below the smallest r. Put W=sum_r 1/r. Then the number of t with no pair satisfying r | N-l is

    O((n+Q²)/(m W)).                                                    (2)

Indeed the count of pairs has constant term mW. Its other terms have frequencies bh/r mod 1, 1<=h<r, separated by at least 1/(4Q²) since each b acts by permutation. The coefficients for each r are

    (1/r) sum_l e(h(a-l)/r),      e(x)=exp(2 pi i x).

Their squared magnitudes sum to at most m/r by completing h, using distinct label residues. The sampling bound in #105 §4 applies to arbitrary complex coefficients supported on n consecutive indices, with squared norm bound O(n+Q²) for the sampling operator. To see this, shift to indices 0 through n-1 before bounding the derivative, which preserves absolute values. Integrate over disjoint arcs of length 1/(4Q²), bounding the square at the center by the mean square plus the integral of the absolute derivative of the square modulus. Cauchy and Parseval bound the derivative contribution by 4 pi n times the sum of squared coefficients. The conjugate transpose has the same norm by Cauchy and duality. Hence the variance sum is O((n+Q²)mW), implying (2). No independent model of the divisibilities is used.

### 2. From rank three to P/4

Let J be any set of R>=P² L^12/X previous residues. Let H be the even heights reducing into J. We prove that outside o(|H|) exceptions every real rank in [3,P/4] has an owner in the sense of (C).

First on each progression of even heights for an individual residue j the step is 2p and the length n is asymptotic to X/(2p). Use (2) with the single label 3 and primes in (L^8,P^.2]. Their reciprocal sum tends to infinity, and P^.4=o(n). Almost all these heights therefore have an owner interval [3,r] reaching at least L^8. This is uniform in j.

Use the dyadic sequence Q=P/4,P/8,... stopping at the last Q>=L^8. For each Q take odd prime labels <=Q/2 and primes in (Q,2Q]. A single incidence covers all ranks in [Q/2,Q]. Here m is comparable to Q/log Q and W to 1/log Q. None of the primes r equals p, since 2Q<=P/2. Split at

    Q0 = X/(P L^6).

For Q<=Q0 apply (2) separately on each progression. The missed proportion per scale is

    O(L²(1/Q+Q/n)) = O(L^(-4)).

For Q>Q0 apply (2) to **all integers** in the block with step 1. The absolute number missed per scale is at most

    O(L²(X/Q+Q)) = O(P L^8).

Since |H| >> P L^12 this again costs O(L^(-4)) in relative terms. There are O(L) scales. Their intervals overlap at the endpoints and the last reaches below L^8, proving the assertion. Switching the ambient interval avoids an unsupported per-progression estimate at Q comparable with P.

### 3. Closing the top interval with the prescribed owner

Let r0 be the smallest of the last D primes below P. PNT gives r0>P/2 eventually, since D=o(P/L). Discard those D indices as possible exceptions for j. Suppose D further failing prime indices exist and let J be a set of D of them. All are <r0. The residue values are distinct. We have D>=P² L^12/X for large P, since sqrt(X/P)/L^11 tends to infinity uniformly.

Take the last D primes for r and labels up to P/4. Now W>=D/P, m is comparable to P/L. Apply (2) with step 1 and Q=P to all integers in the block. There are at most O(P² L/D) misses. As a proportion of H this is

    O(P³ L/(X D²)) = O(1/L).

For all other heights the resulting interval [l,r] covers [P/4,r0]. The prescribed row N-j is divisible by p and covers [j,p], which overlaps the preceding interval. Together with §2 this covers every required rank, with possibly different pairs at different ranks.

### 4. Intersecting the conditions without an independence assumption

On H, §§2–3 of #105 give mean normalized A at least .1214-o(1). Its §§4–5 allow deleting failures of the V and P tests at a cost o(1) in this mean. By §§2–3 above the same applies to failures of the full chain, since A L/P<=1.01 eventually. The retained score, zero elsewhere, thus has mean >.121. If the simultaneous success fraction were at most .01, that mean would be at most .110+.01. This contradicts the choice of J, proving (C). This argument uses the mean on the entire prescribed collection and never intersects two sets only known to have small positive densities.

## First unsupported estimate / gaps

A first failure has V=0. The controls all have many witnesses. In particular a conditional upper estimate when V L/P<=.005 remains possible. Even imposing the full owner-chain conclusion and the P exclusion is insufficient by itself. The controls are not asserted to have all N-l composite. No explicit P threshold is obtained.

## Quantitative gain (or quantified obstruction)

This strengthens #105 from adjacent ranks to every lower rank at once. It rules out an unconditional cap below .1099 on the broader anchors in #104 even after imposing this chain. The gap between V>.399 P/L and V<=.005 P/L is essential.

At the finite example of #105 the two intervals [3,443] and [11,999983] alone suffice, since 443 divides N-3 and p divides N-11. The companion tests the exact intervals and compares direct finite miss counts with the variance argument. The mark cutoff and asymptotic constants are not tested at this height.

## Next action

Study the small-label rows other than the distinguished owner. The supplement below allows every owner to have a cofactor below P, so that restriction alone does not exclude the controls.

## Supplement. Removing the exception at j=3 by varying the prime rank

There is a stronger control with **one and the same row** owning every lower rank. Here the order of the quantifiers changes. Let Z tend to infinity, B=1.001 Z and F=log Z. Choose any single common block with B^(5/3)<=X and 2X<=Z^(7/4). For all but fewer than

    R = ceil(F sqrt(Z³/X))

prime ranks P in [Z,B], the first three inequalities of (C) (the exclusion of P and the V and A tests) hold on more than one percent of the even heights in **each** class j mod the preceding prime p. This is simultaneous over residues, with the exceptional ranks allowed to depend on the block.

In particular choose j=3. Now for every lower prime rank q the owner can always be l=3, r=p. Moreover N-3=p t with 1<t<P, so **every prime factor of this owner row is below P**. This removes an objection to the controls using witnesses as the lower-rank owners. It says nothing about the smoothness of all other rows.

### A. Uniform transfer with varying moduli

Suppose R distinct prime ranks fail and for each pick one failing residue j_p arbitrarily. The preceding primes p are distinct and asymptotic to their respective P. Use the multiset of all selected even heights (with their ranks), of size

    H0 = (X/2) sum_p 1/p + O(R)  comparable to XR/Z.

Let T consist of odd prime labels <=Z, m=|T|. Let b(u) be any common bounded function supported on the integers of [X/2,2X]. Write T(alpha) and b(alpha) for the corresponding exponential sums. Then

    sum_p sum_{l in T} sum_{u+l=j_p mod p} b(u)
      = (sum_p 1/p) m sum_u b(u) + O(Z sqrt(m X)).                     (3)

Indeed, by Cauchy the nonzero frequencies cost at most a constant times 1/Z times the product of the two sampling norms on a/p, 1<=a<p. The choice of j_p only multiplies by phases. By §1 these norms are O(Z sqrt(m)) and O(Z sqrt(X)) since X<Z². The error divided by m H0 is O(Z^(3/2) sqrt(F)/(sqrt(X) R))=O(1/sqrt(F)). The estimate allows arbitrary phases but requires a single common b, which is why we use common cutoffs.

### B. A common marked product sequence

Take b(u) counting products u=q y in [X,2X-Z], q a prime in (B^.751,Z^.999], y odd with a prime >B^.099 and marked by primes in (F^13,Z^.2495] of total log base **B** mass >.2503. These align with the required conditions for every P in the short rank interval. The cofactor satisfies y<=Z^.999, and b<=1 by uniqueness. The count from §1 of the parent note applies with Z as base. To make the slack explicit, omitting primes up to F^13 still loses o(1) in mean. The required mass in log base Z is .2503 log_Z B=.2503+o(1), so the allowance .251 still works with .0005 omitted mass. The smoothness estimate uses eta=.099 log_Z B=.099+o(1), and the five-factor rounding exponent remains <.5. The prime reciprocal sum still tends to log(.999/.751). Thus

    sum_u b(u) >= (X/2) (.1214043 - o(1)).

Every product counted with a label gives an even height in the block. By (3), after normalization by log(P)/P and the uniform o(1) losses in extraction from §3 of the parent note, the mean A score on this multiset is at least .1214043/1.001-o(1), strictly above .121 with fixed slack.

### C. Joint deletion of the other failures

The exclusion of P holds outside o(H0) entries by §5 of the parent note applied separately. For the witness test use only labels <=Z and charge all prime factors through B. For powers and primes <=F^12 use the same bounds as in §4 of the parent note, progression by progression for the small powers. For first powers in (Z/F^12,B] take b(u) in (3) to count the prime divisors in this interval for odd u in [X/2,2X]. This is bounded by two for large Z and sums to o(X), by reciprocal summation. Thus this part costs o(1) in the mean, even on a fixed positive fraction of the multiset.

The central prime range requires care because residues may be chosen adversarially. Suppose a fixed positive fraction fails. Let w_N count these failures at N and M=sum w_N comparable to H0. Two selected progressions intersect at most once in the block since the product of their moduli exceeds X. Hence sum w_N² <= M+R². Use the frequency sum of these weights in §4 of the parent note. Only the diagonal changes. The discrepancy per central dyad is now

    O(sqrt(F (1+Q²/Z) (1/M + R²/M² + F/Q))).

Here M is comparable to F sqrt(X Z), R²/M²=O(Z²/X²), and Z³/X²<=Z^(-1/3). The sum over F^12/2<=Q<=Z/F^12 is o(1). This gives mean log base Z cost through B at most 1+o(1) after normalizing labels by F/Z. Yet on a failure at rank P the number of witnesses among those labels is at most .399 B/F. Consequently the remaining labels alone cost at least

    (1-.399(1.001)-o(1)) (5/3-o(1)) > 1

with fixed slack. This proves the required deletion. The same density deduction as in §4 now contradicts the chosen failing residues.

This supplement uses the congruences at different prime ranks as distinct sampling points. No distribution at one specified exceptional P follows. For example at the finite P above, N=10002829952 gives N-3=999983 times 10003. The companion checks its rectangle and the varying-residue transfer on a small family with deliberately chosen phases. These computations illustrate the proof only.
