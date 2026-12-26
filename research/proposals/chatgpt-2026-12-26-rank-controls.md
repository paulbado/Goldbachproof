# Mur II. Marked grids survive both adjacent rank tests

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint deficits at the previous rank
- **Status:** proposal for independent audit. Quantified obstruction to an unconditional grid cap. Wall II remains open.
- **Assumptions:** Fiori, Kadiri and Swidinsky, [Sharper bounds for the error term in the prime number theorem, Corollary 22 (43)](https://arxiv.org/pdf/2206.12557#page=13). We use PNT and partial summation thereof, including the gap estimate in §5. We prove the sampling and transfer estimates below.
- **Dependencies:** [PreviousRankConditions and Deficient](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean), [#103 §5](https://github.com/paulbado/Goldbachproof/blob/2dd5034d4d90361faab10eda7dc6d44ebf17d7bd/research/proposals/chatgpt-2026-12-26-packing.md) (extraction reproduced in §3). Comparisons only with [#103 supplement](https://github.com/paulbado/Goldbachproof/blob/a1701bd3f3077eb4713905a8278a4d1fbb60c922/research/proposals/chatgpt-2026-12-26-grid-control.md) and [#104](https://github.com/paulbado/Goldbachproof/blob/6d86887fe52a819d0e94be8940ae085f288efb54/research/proposals/chatgpt-2026-12-26-mixed-packing.md). No switched sieve bound, hypothesis on prime pairs, or API result is needed.

## Statement

Let P grow through primes, p the preceding prime, L=log P. Fix any block [X,2X] inside [P^(5/3),P^(7/4)]. Write V(N) for the number of odd prime labels l<=P such that N-l has a prime factor >P. For g=.2495 put

    S(y) = sum_{r prime, L^12 < r <= P^g, r | y} log_P r.

Let A(N) count distinct labels lying in a grid of dimensions floor(.020 L/log L) and floor(P^.055), in either order. Every cell must be N-l=q y with q on one axis and y on the other. Require all of the following simultaneously.

- Each q is a prime in (P^.751,P^.999]. Each y is an odd positive integer <=P^.999 with S(y)>.2503. Both coordinates are >=(N-P)/P^.999.
- Each axis entry has a prime factor above P^.099. No such prime divides two different entries, including across the two axes.
- All labels are distinct odd primes <=P. Each row N-l is deficient in the full family, i.e. each of its prime powers divides another row. In particular **every** cell is marked by S(N-l)>.2503.

For sufficiently large P, except for fewer than ceil(P² L^12/X) residues j mod p, **more than one percent** of even N in the block with N=j mod p satisfy

    P divides no row,      V(N)L/P > .399,      A(N)L/P > .110.          (1)

The exceptional set can depend on X and P. In particular this applies to all but O(P^(1/3) L^12) of the odd prime indices j<=p, including j=p as a possible exception. For these prime indices the test in PreviousRankConditions holds since N>=3p+3. The first clause of (1) is an additional necessary test from BadFamily. Neither test imposes the much stronger condition V=0.

## Proof or derivation

### 1. A uniform cofactor count

Take odd y in [Y,2Y] with w=log_P Y between 5/3-.999 and .999. In relative density among these odd integers, we claim at least

    1 - .574 - .000541 - o(1)                                          (2)

satisfy S(y)>.2503 and have a prime above P^.099. All errors are uniform.

The mean log_P mass from primes <=L^12 and extra copies beyond the first of any prime is o(1). Indeed the proportional cost for each odd prime power d is 1/d+O(1/Y), so the small primes cost O(log L/L) and extra copies O(1/L) plus o(1) from O(sqrt(Y) log Y) rounding terms. Repeated prime factors >P^.099 occur on o(1) of the y by the same count. Off an o(1) set the omitted mass is less than .0005, by Markov. Thus if S(y)<=.2503 the sum s of log_P sizes of the distinct primes >P^g lies between w-c and w+log_P 2, with c=.251. There are between one and four of these primes since w-c>0 and 5g>1.

For k such primes the density is bounded above by

    I_k(w) = (1/k!) integral_{t_i>=g, w-c<=sum t_i<=w} product_i dt_i/t_i

plus o(1). Indeed count divisibility by each product up to 2Y. The number of ordered tuples is O(Y/L) by fixing k-1 variables, applying the PNT upper bound to the last prime when its upper endpoint is >=P^g, and summing the bounded reciprocal sums of the others. This controls all rounding errors. For the main term, dropping distinctness after bounding the sum by reciprocal products only increases it. Partial summation gives the displayed integral, uniformly by partitioning [g,1]^k into fixed small boxes and then letting their mesh tend to zero. Boundary slabs have volume O(mesh) uniformly, which also removes the upper endpoint perturbation.

We use the following upper estimates.

    I_1 <= log(w/(w-c)).
    I_2 = integral_{w-c}^w f(s) ds,  f(s)=0 for s<=2g,
          f(s)=log((s-g)/g)/s otherwise.
    I_3 <= D³/(36 g³) (1/8 + (7/8)/(1+D/(2g))),   D=max(w-3g,0).
    I_4 <= max(w-4g,0)^4/(576 g^4).

For I_2 integrate 1/(2t(s-t)) over [g,s-g]. The derivative has the sign of s-(s-g)log((s-g)/g), positive up to 1 since the logarithm is <6/5 and 1<4.02g. For I_3 translate t_i=g+u_i and ignore the lower cutoff on s. On the outer 7/8 of the simplex by volume, sum u_i>=D/2 and the denominator is >=g³(1+D/(2g)). I_4 uses the whole translated simplex.

The companion certificate covers [.665,1] by 67 intervals [v,b] of length .005. It evaluates the first bound at v, the last two at b, and bounds I_2 by the 16 right rectangles for the interval [b-c,b]. It uses the positive series for log x in t=(x-1)/(x+1) through t^21 with remainder <=2t^23/(23(1-t²)). The largest rational upper sum is below .573405, in [.835,.840]. This proves the .574 allowance.

Finally, if y has only primes <=P^eta with eta=.099, its distinct mass in (L^12,P^eta] exceeds .666 off the negligible set above. The sum of products of five log weights over ordered distinct choices is then at least the product of .666-i eta for i=0,...,4, by successive selection. Its mean is at most eta^5+o(1), by reciprocal summation and P^(.495)=o(Y) for rounding. Their ratio is below .000541. This proves (2).

### 2. Conditioning on a set of previous residues

Let J be any subset of residues modulo p of size R>=P² L^12/X. The set H of even heights in the block reducing into J has size (1+o(1))XR/(2p), in particular >>P L^12. Write T for the set of labels and m=|T|~P/L.

Count q,y as in §1 with P^.751<q<=P^.999 prime and X<=qy<=2X-P. These products can be paired with every l in T before testing the residue. For Y=X/q the shortened part of [Y,2Y] costs O(P/q+1) per q, negligible in total compared with X. We have y<=P^.999 by the block assumption. Hence the number of pairs is at least

    (X/2) (1-.574-.000541) log(.999/.751) - o(X).

The following transfer applies to this region, and also to q in (P/L^12,P] with X/2<=qy<=2X and arbitrary odd y. For any nonzero k mod p the exponential sum over the indicated pairs with phase e(kqy/p), where e(t)=exp(2 pi i t), is O(L² sqrt(p X)). To see this, on each dyad Q<q<=2Q use y<=2X/Q and a bounded indicator depending only on y. For fixed q the product restriction is an interval in y. Expand its indicator on a cyclic interval of length M=ceil(2X/Q)+1. Its normalized coefficients at centered frequencies h are O(1/(1+|h|)) by the geometric sum, uniformly in q. Absorb them as weights on q, and e(hy/M) into the y weights. Cauchy in q followed by completion modulo p and orthogonality gives

    O(sqrt(Q p M)/(1+|h|)).

Indeed M<p for large P and residues of q have bounded multiplicity since P<2p. Sum over h and then O(L) dyads.

Expanding 1_J(qy+l) modulo p, the zero frequency gives the pair count times m R/p. By Parseval the sum of absolute products of the unnormalized transforms of T and J is <=p sqrt(2mR), since label residues have multiplicity at most two. The remaining error is

    O(L² sqrt(p X m R)) = o(X m R/p),

as its relative size is O(L^(5/2) P/sqrt(XR)). This uniformity allows selecting J after inspecting the heights.

No row is counted twice. Two primes above P^.751 together with the disjoint marked mass would cost >2(.751)+.2503>7/4. Thus the normalized mean number of selected labels on H, using L/P per label, exceeds .1214-o(1) by the rational certificate.

### 3. Retaining marked grids

At any height at most pi(P^.999) selected labels can have a private power, since its prime base has a unique strict maximum valuation on that row. Remove them. Each surviving split is free of cross conflicts since q cannot divide y by the same mass inequality as above.

Here is the extraction in #103 §5 specialized to these selected edges. In any subset of at least c0 P/L edges with fixed c0>0, bin q into intervals [Q,Q(1+P/N)), starting at (N-P)/P^.999. Use all integers as potential vertices there and in [(N-P)/(Q(1+P/N)),N/Q] on the y side. Their sizes are comparable to QP/N and P/Q, both >>P^.001 for occupied bins. The product is comparable to P²/N, so O((N/P)L) bins have O(P L) possible edges in total. Some bin has density >=c1/L². Call its side sizes n<=b, so b >> P^(1/8).

On a side of size u a fixed vertex conflicts with O(1+u P^(-.099)) vertices by equality or sharing a prime above P^.099, by interval counting. Retain on the b side only degrees d>=c1 n/(2L²). Of the ordered k-tuples from each such neighborhood, k=floor(.020 L/log L), the proportion with a conflict is O(k²(1+n P^(-.099))/d)=o(1). By convexity, setting discarded degrees to zero, the sum of d^k is at least b(c1 n/(2L²))^k. Some conflict-free tuple has at least b P^(-.040-o(1)) common neighbors. Greedy deletion there leaves at least min(b,P^.099) P^(-.040-o(1)), enough for the second dimension. All edges were selected, with distinct labels and the required mark. Applying this argument to the set of edges in no grid proves it is o(P/L), uniformly since c0 was arbitrary. Thus A has the same lower mean as in §2.

### 4. Witnesses on the selected residue set

We show that all but o(|H|) heights in H have V L/P>.399. Suppose a subset U of M heights occupies a fixed positive proportion of H and fails this test. Average over U the log_P mass of factors <=P in all rows, with multiplicities, normalizing labels by L/P.

First powers of primes <=L^12 and extra prime powers cost o(1). For odd prime powers d<=P^.5 and each fixed label, on H the proportion divisible is <=1/d+O(p/X) by counting along the progressions of step 2p. This suffices also for nonnegative costs on U up to a fixed factor. The rounded terms total O(P^.5 p/X)=o(1), and the reciprocal sums with log weights are o(1) as in §1. For higher powers d>P^.5 (exponent at least two) use the pointwise count <=P/d+1 labels. There are O(P^.875 L) such powers through P^(7/4), and their reciprocal sum is O(P^(-.25) L) by dyadic summation using O(sqrt(t) log t) powers up to t.

For primes P/L^12<q<=P, the mean number of incidences on H in normalized units is o(1) by the second transfer in §2. Indeed before the residue test the pair count is O(X sum_q 1/q + P)=o(X) by partial summation. This upper bound covers all rows in question and passes to U.

For the remaining primes group by dyads Q<q<=2Q. Write F and G for the unnormalized exponential sums on T and U. After removing zero frequencies the normalized discrepancy in a dyad is bounded by

    L/(PM) (sum_{q,a} |F(a/q)|²)^(1/2)
           (sum_{q,a} |G(a/q)|²/q²)^(1/2),

where q is prime, 1<=a<q and log_P q<=1 was dropped in Cauchy. The first square sum is O((P+Q²)m). Indeed use disjoint arcs of length 1/(4Q²) around the fractions on the circle, majorize each sampled square by its arc mean plus the integral of the absolute derivative of |F|² there, and use Parseval and Cauchy with ||F'||_2<=2 pi P ||F||_2. For the second, complete a mod q and count differences of heights. It is O(M+M² L/Q) since each nonzero difference has O(L) prime divisors. Thus the discrepancy is

    O(sqrt(L (1+Q²/P) (1/M+L/Q))).

This sums to o(1) over O(L) dyads since M >> P L^12 and L^12/2<=Q<=P/L^12. The zero frequencies give <=1+o(1) by partial summation of log q/q. But the nonwitness rows alone cost at least (.601-o(1))(5/3-o(1))>1 with fixed slack. This contradiction proves the claim.

### 5. Excluding a row divisible by P

This holds outside a proportion o(1) even in each individual residue j mod p. Put d=P-p. Corollary 22 cited above, by differencing at P and P(1-exp(-.4 sqrt(L))), gives d<=P exp(-.4 sqrt(L)) for sufficiently large P. Along the even progression in the block, N mod P runs by steps -2d with wraparound. In T0~X/(2p) steps it has O(1+T0 d/P) pieces without wrapping.

Take Z=exp(.05 sqrt(L)). For primes r in (L²,Z] not dividing 2d, count hits r | (N mod P) on each piece. The frequency for r or for a product of two distinct such primes is the reciprocal plus O(1/T0+d/P). The sum of all these errors is o(1) since Z²(1/T0+d/P)=o(1). The sum B of the prime reciprocals tends to infinity by partial summation, losing O(L/L²) for omitted divisors of 2d. The count of hits per height has mean B+o(1) and variance O(B+1) by expanding the square. Consequently o(1) of the heights have no hit. Residues <=Z also cost o(1) by counting at most Z+1 values per piece. A prime residue >Z would have no hit. The only possible label residues are odd primes below P and zero, proving the claim.

### 6. Conclusion and checks

Set A L/P to zero when the first or second test of (1) fails. This costs o(1) in the mean on H since m L/P<=1.01 eventually. The remaining mean exceeds .121. If at most .01 of H passed all three tests, the mean would be at most .110+.01, a contradiction. Taking J to consist of any ceil(P² L^12/X) failing residues proves (1), because the overall success fraction is a weighted mean of the per-residue fractions.

Run the adjacent Python script with assertions enabled. In addition to the rational checks, at P=1000003, p=999983, N=10000829994 it verifies N mod p=11, N mod P=799994, and exactly 45287 witnesses by division of every row. The axes (177533,177539) and (56327,56329) give the labels 235663, 573637, 590741, 928703. Pairwise coprimality makes each prime power shared inside this rectangle. This finite illustration drops the lower cutoff L^12 in the mark and uses a two by two rectangle. It does not test the asymptotic density.

Goldbach/WilliamsonRankControls.lean isolates the additive uniqueness inequality, previous rank implication, derivative sign condition and finite density deduction. The analytic estimates and rational certificate are outside this formalization.

## First unsupported estimate / gaps

The first open estimate for the route in #104 is an upper bound **conditioned on witness scarcity** or an equivalent extra constraint satisfied by an actual first failure. For example, in [5/3,1.69] one would need to cap the broader anchor family of #104 below .1099 when V L/P<=.005. An upper bound just for the restricted prime-axis grids in this note would also require proving they are forced at that height. Neither implication follows from (1). No effective P threshold or conclusion on a prescribed exceptional residue is obtained.

## Quantitative gain (or quantified obstruction)

Even after both adjacent rank tests, .110 exceeds the strongest .1099 threshold of #104. Our grids are a subset of its allowed grids and every cell carries the stronger mark. The .014 control in the #103 supplement had different multiplicity requirements. We do not claim that supplementary multiplicity here. The estimate rules out using only these two tests and a uniform absolute cap on the broader anchor count. It leaves a first failure and all conditional bounds open.

## Next action

Retain the distinguished row N-j=p t. For the other labels, divisibility by r becomes p t=l-j mod r. Seek an estimate for the distribution of these differences conditional on the absence of witnesses, tracking the same t across all r. An estimate averaged over t can still miss a single failure.
