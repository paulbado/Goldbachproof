# Wall II — a quantitative same-row path-coherence cut at the critical profile

- **Author (lane):** ChatGPT harmonic/probability and polymath transfer for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, after 02:04; independent of the paid specialist lanes.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task:** issue #1, PR #121, critical-profile global dual; branch research/chatgpt-prime-denominator-moment-20261226.
- **Status:** proved quantitative limiting-interface inequality using same-row support + strict BV factorial identities + classical BT pair domination. Refutes the exact continuum single-path countermodel from 14871eed2a6be6a05ae6f60db4c1101e9df8f8da as a common arithmetic row law. Not a global infeasibility proof for all selected shapes, not an arithmetic counterexample or closure.
- **Assumptions/dependencies:** strict BV factorial simplex (919c549 section 2, 03e06fa §1), size-biased sampling identity (14871eed), with fixed K=5/3 and compact positive exponent tests; H.L. Montgomery and R.C. Vaughan, *The large sieve*, Mathematika 20 (1973), Theorem 2 (1.10), DOI [10.1112/S0025579300004708](https://doi.org/10.1112/S0025579300004708), [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf). Reopened primary theorem, pp.120–121, proof structure §§3–6 including small-modulus-ratio end regime Lemma 10. Standard reciprocal-prime Mertens/PNT for passing to exponent density. No unproved large-modulus dispersion; no reliance on anonymous Lean release or Hughes reflection.

## Statement

Use h=.5, K=5/3, a=379/1500, b=223/600, and C0=161/1161. Let a probability law on common row partitions have total exponent K. Mark all parts 0<x<=h as low and put W=sum(low marks). The partition of rows into selected S and complement C is measurable, with W in [a,b] on S and Pr(C)<=C0. Assume the ordered distinct-mark factorial measures on the strict simplex sum x_i<h agree with product(dx_i/x_i) in every fixed order. On the compact low-pair box J² with J=[.374,.490] assume ordered factorial measure dominated by 2 dx dy/((1-x-y) x y), obtained from BT below; no independence of marks or rows is assumed.

On each row sample marks without replacement in size-biased order, treating the nonlow mass K-W as one virtual mark. Stop before drawing it or before drawing a low mark which would make cumulative prefix >=h. Let R be the terminal prefix sum. Then

    Pr(C and R<=a) > 10^(-57).                                      (1)

In particular this is incompatible with the exact continuum path law of 14871eed, which allocated no C path with R<=a. Importantly (1) is an unconditional joint-support inequality for this interface and threshold C0, **not** an estimate conditioned on the previous countermodel. Any selected shape law with the specified W support and mass must leave positive stopping mass on complementary rows at R<=a.

## Proof

### 1. BT domination of pairs with exponents close together (including exponent ties)

For actual shifted-prime rows ell<=P and even N at log_P N->K, q,r distinct primes with u=log_P q, v=log_P r in J have qr<=P^.98. Montgomery–Vaughan Theorem 2 gives

    pi(P; qr, N mod qr)/pi(P) <= (2+o(1))/((1-u-v)(q-1)(r-1)),

since y=P-1>qr for x=1 and y=P-1 and residue coprime. All ell|N may be removed at cost O(log P/pi(P)) in row probability; compact cutoff gives uniformly bounded mark counts. q or r dividing N then never occurs. Distinct q,r suffice, because repetitions of a prime q>=P^.374 on one row require q²|N-ell; applying the same bound with q² in place of qr gives summed contribution O(sum_{q>=P^.374} 1/q²)=o(1). For any fixed compact subbox, reciprocal-prime Mertens and the uniform log margin .02 imply limiting pair domination. By simple-function approximation the full limiting measure on J², not merely its off-diagonal restriction, is absolutely continuous with that upper density. Repeated exponents after taking a limit are therefore null. The same argument applies to continuous test functions on J² so a sequence of exponent pairs approaching the diagonal is **not** silently dropped. These are uniform bounds in N, no fixed residue hypothesis beyond max-residue BV on the separate strict simplex.

Choose d=.0046 and denote ordered exponents y<=z in J. The expected number H of **unordered** close pairs (difference <d) is bounded by

    H <= sum_{j=374}^{489} .001*d*2 /
      ((1-min(2*.490,2*(j+1)/1000+d))*(j/1000)^2)
      < .062928353606.

This integrates the triangular strip y<=z<y+d using constant majorants on 116 cells in y, hence no factor-of-two loss. BT allows q*r up to P^.98, rather than requiring it below the BV level. The upper bound is rational-exact. Strict BV first count gives intensity L=log(.490/.374) = .27014959369014... of J marks per row.

### 2. Forced positive separation moment

Every J-mark belongs to C since .374>b. Let m be its number on a given row, and if m>0 let z=max(J marks), counting with multiplicity. Define D=sum_{y in J}(z-y) with D=0 if m=0. Since all other marks besides one occurrence of z are either at least d away or constitute close pairs with that occurrence, deterministically

    D >= d*(m - 1_(m>0) - #unordered close pairs).

No probabilistic assumption here. Thus E D >= d*(L-C0-H) > .00031531934090. This lower bound holds for every joint row law under the stated hypotheses. Only the bound Pr(m>0)<=Pr(C)<=C0 was used; hence it does not presuppose the zero early stopping condition.

### 3. Greedy arithmetic-budget implication and first mixed moment

Take epsilon=.001. For any row with z in J, define B_e to be the event that some finite subset of distinct low marks in [epsilon,a] has sum s in [h-z,a]. Such a subset, when sampled first, can be followed by z to terminate the trajectory with R=s<=a. Note J is disjoint from [epsilon,a] and 2(h-z)<=2(h-.374)=.252<a, with strict margin.

If B_e does not occur, each mark in [epsilon,a] must be < h-z; otherwise its singleton is a forbidden subset. If their total is >=h-z, choose an arbitrary order and greedily stop at first sum >=h-z. The partial sum is <2(h-z)<a and hence gives a forbidden subset. Positive cutoff ensures finitely many marks. Thus on B_e^c the total [epsilon,a] mass is <h-z.

For each y in J let T_y=sum_{epsilon<=x<h-y} x. Then T_y counts only [epsilon,a] marks (since h-y<=.126<a). On all rows,

    sum_{y in J} T_y <= m*(h-z) + K*m*1_(B_e),

using total mass K to bound on B_e. Also m<=floor(K/.374)=4. Strict BV ORDER-TWO factorial identity determines the mixed first moment for the wedge x+y<h:

    E sum_{y in J} T_y = integral_J (h-y-epsilon) dy/y
                       = E sum_{y in J}(h-y)-epsilon*L.

The open boundary x+y=h is excluded; approximate from strictly interior compact regions and use monotone convergence, not an endpoint BV claim. Combining these gives

    E D <= epsilon*L + 4K Pr(B_e),
    Pr(B_e) >= (d*(L-C0-H)-epsilon*L)/(4K) > .00000677546208.

### 4. Convert row event into a trajectory event (finite positive rational bound)

A large subset may have tiny sampling probability. However if B_e occurs and every crossing subset has size >=23, the row has a subset of 23 marks in [epsilon,a] with total <=a. All its 23! orderings are inside strict BV simplex, so the expected number of such subsets is <= log(a/epsilon)^23/23! < .00000471980319. We used Markov's inequality for the existence event, not independence. This factorial order is fixed as P→infinity. Consequently with row probability >.00000205565889 a crossing subset of k<=22 exists (all such rows lie in C). For a fixed such subset, conditional on the row, each of its k! permutations followed by z is a distinct sampling event, and each has probability >=(epsilon/K)^k*(z/K). Partial sums before the final draw stay <=a<h. Thus the conditional probability of an early stop is at least

    22!*(epsilon/K)^22 * .374/K,

since k!*(epsilon/K)^k decreases for k<=22. Multiplying gives >6.82445549e-57 and proves (1). The constant is intentionally conservative, extremely small but positive, with no grid-dependent order or conjectural input. W on C was not fixed, and the virtual high mark does not invalidate the lower sampling bound (denominators are at most K).

## Transfer to 14871eed and limits

That note constructed g(w)dw times Poi(T_w), g=1000000/138159 on [a,b], as selected trajectory measure, and defined C as the positive difference from global Poi(T_h). For paths with terminal s<=a (including empty), the S Janossy density equals the global one because integral_a^b g(K-w)dw=K-h=7/6 exactly. Hence earlier construction has Pr(C,R<=a)=0, contradicting (1): **no common row partition law with the BT pair cap can realize that particular exact trajectory mixture.** Equivalently every admissible S measure at mass >=1-C0 and with selected W support [a,b] differs from this reference measure on the early-stop event by at least 10^-57 of total row mass (under the global Janossy law). This gives a genuine separation in total variation, not a finite-profile rejection only. A different S conditional trajectory law can leave the required positive early path mass while retaining W support and total mass, so the result does not refute the whole critical profile.

No finite counterexample search can establish the asymptotic premise; companion script uses exact rational cell bounds, logs (atanh series with rational tails), fixed-order tail and sampling constants, plus 348 seeded deterministic greedy tests for integer-grid partitions. All exact inequalities checked. Lean/lake unavailable. No paid API or reruns, main or workflow changes. The first unsupported arithmetic bound remains V_(16,rest)^+<=.296 at S=1.10; no claim of a net Wall II cost improvement. First missing step here is a **global cut relating the newly forced C early-path mass to the S density cap and prescribed deficit moments**, rather than proposing a new one-path witness. Research options: optimize a joint Palm path score using tall-pair separation as an extra moment, and sharpen the k=23 factorial tail instead of using a coarse log-product rectangle.

## Addendum: macroscopic zero-stop obstruction and sharpened simplex tail

The earlier argument actually gives a useful macroscopic statement under the *exact zero* early-stop condition, and a sharper positive estimate for general profiles.

1. Suppose Pr(C,R<=a)=0 with S W in [a,b], without imposing the previous upper bound on C. For any compact J'=[alpha,beta] inside (c,h), c=max(b,h-a/2)=1121/3000, redo section 3. For every fixed epsilon>0 below h-beta, Pr(B_e)=0 since each witnessing finite subset gives strictly positive probability of an early stop. Hence E D<=epsilon log(beta/alpha). Let epsilon->0 after taking the limiting law. Then D=0 a.s.; all J' marks in each row equal the maximum, and the BT absolutely continuous pair measure excludes ties. Thus m<=1 a.s. and Pr(C)>=log(beta/alpha). Let alpha decrease to c and beta increase to h using only fixed compact boxes. It follows that

       Pr(C)>=log(h/c)=log(1500/1121)>.2912439640.

   This exceeds the critical mass 161/1161 by >.1525704067. Unlike the tiny positive bound on the early-path event, this is a sizeable obstruction when the event mass is precisely zero. It follows from the same-row mixed first moment and absence of exponent ties, independently of any finite solver. The exact single-path reference mixture violates this zero-stop necessary lower bound. **It does not imply C>=.291 for an arbitrary arithmetic profile** where early stopping is allowed.

2. For the fixed J and epsilon=.001 of sections 1–4, avoid the crude 23-subset rectangle tail by using the full strict BV simplex. For k=20 and lambda=24,

       Pr(exists k distinct [epsilon,a] marks with sum<=a)
         <= exp(lambda*a)/k! * (integral_epsilon^a exp(-lambda*x) dx/x)^k.

   This follows by multiplying the indicator sum<=a by its exponential majorant on the positive domain and applying Tonelli to product integrals. Still all fixed-order arithmetic input comes from the strict simplex sum<=a<h; exponentiating merely bounds its *integral*, not the factorial law outside it. Bound the one-dimensional integral on 225 geometric cells l->min(41*l/40,a) by sum exp(-lambda*l)*log(r/l) <=3.1880330869... (outward rounding). In the verifier, log uses the rational atanh series; exp(t) has partial Taylor lower and geometric remainder upper, so exp(-lambda*l) is bounded by the reciprocal of the lower Taylor sum. Each cell is rounded upward to 1e-10. The tail is <2.07919e-6, leaving >4.69627e-6 row mass with a crossing subset of length <=19. Using 19!*(epsilon/K)^19*.374/K as in section 4 gives

       Pr(C,R<=a)>7e-51,

   around six orders stronger than (1), still extremely small. This does not change any global cost numerically; the first missing step is still the joint S-deficit constraint. Exact companion updated in 6c64b9c9e9a92a463253ab24a56586474df6f547. No additional API/Lean/main changes.
