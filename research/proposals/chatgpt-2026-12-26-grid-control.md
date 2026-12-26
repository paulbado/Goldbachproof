# Mur II. Many grids sharing just one label, and a control family with abundant witnesses

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#103 at 2dd5034](https://github.com/paulbado/Goldbachproof/tree/2dd5034d4d90361faab10eda7dc6d44ebf17d7bd)
- **Task ID:** issue #1, joint deficits and a counter-obstruction at fixed heights
- **Status:** proposal for independent review. A necessary condition and an obstruction to using that condition alone.
- **Assumptions:** [Akbary–Hambrook Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730#page=3), PNT and reciprocal-prime Mertens. The random coloring in §2 is a finite existence argument. No random hypothesis on the primes.
- **Dependencies:** [packing §§1–5](chatgpt-2026-12-26-packing.md) and its elementary sieve inputs. The control family additionally uses the low mean argument of [#97 §1](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-spacing.md), repeated briefly in §4. No use of #97's high-prime dispersion.

## Statement

Keep the notation of packing. For sufficiently large P, at **each** even height with 5/3<=K<=7/4 and at most .005 P/L witnesses, more than .006 P/L deficient anchors each admit at least floor(L^.68/2) grids

    N-l_ij = x_i y_j,     floor(.015 L/log L) by floor(P^.055).            (1)

For a given anchor these grids have pairwise disjoint label sets **apart from the anchor itself**. The unordered factorizations of the anchor differ. Both axes consist of composite integers <=P^.9999. In each grid the labels are distinct odd primes <=P, all rows are deficient, each axis entry has a prime factor >P^.099, and no such prime divides two axis entries. The rank assertion of packing applies separately in each grid. No claim of disjoint large primes between different grids is made.

The general version of packing §4 through 2-epsilon holds with the same anchor and witness constants, replacing .015 by .03 epsilon, .055 by .11 epsilon, .9999 by 1-delta/2 and .099 by epsilon/5.

**Control.** For any [X,2X] contained in [P^(5/3),P^(7/4)], at least .005 of the even heights in it have BOTH more than .39 P/L witnesses AND more than .014 P/L deficient anchors satisfying (1) with all its multiplicity requirements. Moreover those anchors can satisfy S_.2495>.2503 from the packing proof. Thus even this many intersecting grids cannot be prohibited by a bound valid at every height without using a further hypothesis. This leaves open an estimate exploiting scarcity of witnesses jointly with the grid.

## Proof or derivation

### 1. Redistributing small prime factors

Set J=log L. All but o(P/L) rows have at least floor(.99 J) distinct prime factors in

    L^12 < q <= P^(1/J²).                                                (2)

Indeed the first and second factorial moments of this count under the uniform measure on labels are asymptotic to J and J². Use packing §2 with moduli supported below P^.4. The first main sum is log log(P^(1/J²))-log log(L^12)+o(1) = J-O(log J). The second is its square up to o(1) before normalization by the label count, since the repeated-prime correction is bounded by the sum of 1/(q-1)² there. Nonreduced moduli have the same negligible total as in packing §2. Thus the variance is o(J²), uniformly in N. The cutoffs in (2) are eventually below every fixed positive power of P.

Start with the eligible splits in §3 or §4 of packing, before extracting grids. Remove rows exceptional in (2), and rows divisible by q² for some q in (2), costing o(P/L) by summing P/q²+1. On each remaining row take floor(.99 J) such factors and redistribute them independently between the sides. Their entire product is at most P^(1/J), so the enlarged capacity 1-delta/2 suffices. Keep both sides nonempty in the redistributed factors. The pre-existing large primes stay on their respective sides, ensuring composite axes and distinguishing the sides even in an unordered factorization. Thus the number of possible splits per row is at least

    2^floor(.99 J)-2 > B=floor(L^.68),

as .99 log 2>.68. For each label choose B different splits, numbered arbitrarily from 1 through B.

### 2. Simultaneous extension at the anchor

Fix a split number i. Assign just this split to each retained label. In **any** subset of at least P/L^1.69 labels, packing §5 yields a grid of the required dimensions. Indeed some bin has density at least a fixed constant times L^(-2.69), with the same product estimate and smaller side at least a constant times P^(delta/2). The union bound for conflicting pairs is still o(1) in neighborhoods of relative size at least a constant times L^(-2.69). With first dimension floor(alpha L/log L), the surviving conflict-free second dimension is at least

    min(m,P^eta) P^(-2.69 alpha-o(1)),

where m is the larger side size. Here 2.69 times .015 plus .055 is less than .099, and 2.69 times .03 plus .11 is less than .2. Consequently in **every** subset the number of labels in no such grid within the subset is less than P/L^1.69. Otherwise the subset of these unused labels would contain a grid.

Color the retained labels independently and uniformly from 1 through B. For label l and index i, test for a grid in split system i through l, with all its other labels colored i. The failure event ignores the color of l. If l itself has color i, such a failure makes it an unused label in that color class. Therefore

    sum_l Pr(failure at l,i) = B E[number unused in class i] <= B P/L^1.69.

The expected number of failed label-index pairs is at most B² P/L^1.69 = o(B P/L). Choose a coloring attaining at most that number. At all but o(P/L) retained labels at least half the tests succeed. Taking one grid per successful test gives the asserted pairwise intersection property. This proof applies to any starting collection of eligible splits of positive normalized size, and loses only o(P/L) labels.

### 3. A lower bound in a full block of heights

Put v=.2495, c=.2503. For an odd integer y write S(y) for the sum of sizes log_P r over distinct primes L^12<r<=P^v dividing y. In the notation of packing this statistic on a row is S_v. Count products q y=N-l with

    P^.751 < q <= P^.910 prime,    S(y)>c,    X<=N<=2X.

For fixed q,l the odd integers y run through an interval of length X/q>=P^(5/3-.910), which exceeds P^(3v) by a fixed power. For a product d of at most three distinct primes used in S, the proportion divisible by d is 1/d+O(q/X) by oddness. Even summing over all triples, including the lower-order terms, the errors are o(1). Thus the first three moments over this interval are, uniformly,

    v+o(1),     3v²/2+o(1),     17v³/6+o(1).

For the third moment the distinct triple gives v³, two equal indices give 3v³/2, and three equal indices give v³/3, by partial summation. Each product of marginal sums loses o(1) when coincidences are excluded because the primes exceed L^12.

For s>=0 the polynomial s(s-c)(.9-s) is at most .065 times the indicator of s>c. Its interior maximum above c lies between .65163 and .65164 by the derivative. Its mean is

    (.9+c) 3v²/2 - 17v³/6 - .9 c v + o(1) = .00719908963333... + o(1).

Consequently more than .11 of these y qualify for all large P. There is no double counting for fixed N,l: two such large primes plus the small mass would cost more than 2(.751)+c>7/4. Each odd y gives an even N. Summing over q and l, dividing by the number of even heights and normalizing by L/P, yields a mean count at least

    .11 log(.910/.751) - o(1) > .02112 - o(1).

The interval endpoint errors contribute o(1), since P^.910=o(X). Here q<=P^.910 and y<=P^.999. These are eligible splits with the required capacities, irrespective of which split a greedy packing algorithm might produce. Also S_v(N-l)=S(y). Delete smooth sides at normalized cost <.000541, repeated large primes and private powers at cost o(1), exactly as in packing §3. Apply §§1–2 at each height. The unused-label estimate there is uniform even if some individual bin collections are small. The mean normalized count of anchors exceeds .020 for sufficiently large P.

### 4. Separating the witness-rich controls

For clarity, all but O(P^.99999) heights in the band have more than .39 P/L witnesses. If there were ceil(P^.99999) failures, the mean normalized log cost through P^.99999 would be at most .99999+o(1) on that selection, by #97 §1 using 2(.99999)<1+.99999. Explicitly the normalized discrepancy per dyad Q above L^12 is

    O(L sqrt((1+Q²/P)(1/M+2L/Q)))

for M selected heights. This follows by sampling the label polynomial on fractions a/q separated by order 1/Q², then completing the height polynomial over a mod q and counting prime divisors of nonzero differences. Summing dyadically gives o(1). The remaining smaller primes and higher powers cost o(1) as in packing §2. The switched log budget at the top gives total at most

    .99999 + 8 (1/(.25-.00001)-4) + o(1) < .61(5/3).

This contradicts the cost of the nonwitness rows alone. The exceptional heights occupy o(1) of each block and have at most (1+o(1))P/L anchors each. If fewer than .005 of all heights had both stated properties, the mean normalized count would be at most .014+.005+o(1), contradicting §3.

### 5. A finite check of the intersection and deficiency definitions

Take P=1000000007 and N=1062626052213568. Two pairs of axes are

    (34500045,34500049) times (30800693,30800699)
    (48300063,48300071) times (22000495,22000507).

The corresponding label sets are

    {427479317,550682113,634479611,757682383},
    {2077571,178081627,581678423,757682383}.

The four axis entries in each grid are pairwise coprime, so each prime power on a row divides another row of that grid. Both grids therefore consist of deficient rows even before adding any of the other labels. The common label 757682383 has two different allocations. Meanwhile N-47 is prime and exceeds P. Trial division in the companion verifies all of this, including the height range. These two-by-two grids only test the definitions and give no asymptotic threshold.

## First unsupported estimate / gaps

The control proves that a uniform upper bound below .006 for the normalized anchor count is false, subject to the cited inputs. It does not exclude an upper bound restricted to a first failure. The grid family across colors is not asserted to have disjoint prime supports. An argument using the entire rank chain could distinguish the controls from a bad family.

## Quantitative gain (or quantified obstruction)

Each selected anchor now supports a growing number of different allocations of its factors with disjoint sets of other prime labels. The control has more than twice the required anchor count while having at least 78 times the witness threshold. This isolates a specific limitation of the necessary condition.

## Next action

Compare the grids against a statistic conditioned on the previous ranks. A count of their labels or algebraic relations without an additional condition is insufficient. The companion checks the scalar comparisons, uniqueness and finite color events. Lean on #103 addresses only packing.
