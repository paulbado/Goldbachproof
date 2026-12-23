# Mur II. Growing prime grids forced at one height

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint deficits, simultaneous prime and cofactor neighborhoods
- **Status:** new proposed pointwise dichotomy, for independent review. No exclusion of an isolated bad height and no numerical P0.
- **Assumptions:** PNT and Mertens, Montgomery–Vaughan Brun–Titchmarsh (BT, constant 2), [Akbary–Hambrook Cor. 1.4 (1.3)](https://arxiv.org/pdf/1309.2730) with least-prime cutoff, elementary Selberg square derived below. No prime tuple conjecture or distribution of primes in short intervals.
- **Dependencies:** small-prime argument of #58 §4 and divisor switching of docs/switched-sieve.md Theorem S (the required sieve constant is derived here). Compare the deficient core at 319a314b544d785b9ede1ad126a3ee1b144d7f12. This proof does not use #75, its pair cap, or any API estimate.

## Statement

Let P tend to infinity through primes, L=log P, N even, K=log N/L in [5/3,1.667]. Rows are N-ell for odd primes ell<=P. A row is deficient when no prime power dividing it divides it alone. Put

    a=.6671, b=.99998, w=L/100000, W=product_(p<=w) p,
    B=product_(p|WN) (1-1/p)^(-1), d=B/L,
    k=floor(.16 L/log L).

At **every** such N, for all sufficiently large P, at least one of the following holds.

1. At least .001 P/L rows have a prime divisor >P.
2. At least .0018 P/L distinct deficient rows occur as anchors of complete grids of distinct prime labels
   ell_ij=N-q_i m_j, with k distinct primes q_i in (P^a,P^b], and at least floor(P^.005) distinct positive integers m_j, **or the transpose in the sense that the m side has k vertices and the q side at least floor(P^.005)**. Each label is an odd prime <=P and each row of the grid is deficient. Both sides use only integers below P. All anchors and all their completions can be taken from one common surviving graph (a disjoint union of cells as defined below).

There is a quantitative excess in alternative 2. In each cell let X be the side with fewer vertices, Y the larger side, n=|X|, m=|Y|. Every surviving edge (x,y) has at least

    (1.035 d n)^(k-1)                                               (A)

ordered completions (x,x2,...,xk) by distinct vertices on X, including x first, adjacent to y and with at least

    (1.03 d)^k m                                                    (B)

common neighbors in the surviving Y graph, including y. All these tuples obey the explicit divisibility restriction of §3. Even allowing the local correction of §5, (B) exceeds the unit-residue reference d^k m times that correction by at least 1.02^k. The reference is defined algebraically. It is not assumed to predict any actual prime count. The theorem is stronger than a lower bound on the two individual degrees. Each anchor has many simultaneous completions and each such completion shares a polynomial number of neighbors.

## Proof or derivation

### 1. Force log mass in the balanced range

Write n(h) for the number of rows divisible by h. The sum of log(N-ell) is (K+o(1))P by PNT. All terms with prime-power exponent j>=2 in the valuation expansion have total weight o(P). For p^j<=sqrt P use BT on reduced residues and sum log p/phi(p^j) over j>=2, giving O(P/L). For larger powers use P/p^j+1, the convergent weighted tail and O(sqrt N log² N)=o(P) for the ones. For p|N only the row ell=p can occur and the total over these bases is O(L²).

For p<=sqrt P/L^10 use Akbary–Hambrook with x=P, Q=sqrt P/L^10, Q1=L^10 on primes p>Q1. Their least prime factor exceeds Q1. The summed maximum counting errors are o(P/L) by (1.3), since the terms before the L^(9/2) loss are O(P/L^10+P^(11/12)+P^(5/6)L). Smaller primes cost O(P log L/L) by BT. Thus first powers through this cutoff cost at most (.5+o(1))P by weighted Mertens. Continue by BT and partial summation to P^a. The resulting total first-power cost divided by P is at most

    .5 + 2 log(.5/(1-a)) + o(1) < 1.3136 + o(1).

For P^b<q<=P the corresponding upper bound is

    8 (1/(1+b-K)-1/(2-K)) + o(1) < .00145 + o(1).                  (1)

Here are details to make the constant independent of a quotation of the two-form sieve. Switch to h=(N-ell)/q in [(N-P)/P,N/P^b], omitting ell|N at negligible cost. For each (h,N)=1, h odd, sieve q and N-hq on an interval of length Z=P/h. For a prime p the number of excluded roots is 1 if p|hN and 2 otherwise. Let G(D) be the squarefree sum up to D of the multiplicative function with prime values roots/(p-roots). With D=sqrt(Z)/L^20 the upper bound is Z/G(D)+o(Z/L²) uniformly. Indeed the Selberg square with lambda_1=1 has main quadratic form sum_j y_j²/g(j), where g is this multiplicative function, y_j=sum_(j|l) lambda_l density(l) and density is the product of roots/p. Take y_j=mu(j)g(j)/G(D) and invert, so |lambda_l|<=product_(p|l)(1+g(p)) <=3^omega(l). Counting roots by CRT gives a total error at most sum_(l,r<=D) 6^omega(l) 6^omega(r) << D² log^10(2D), using the sixfold divisor function. Primes among the two forms at most D cost O(D) more.

For the reference roots 1 at 2 and 2 at every odd prime, G(D)~log²(D)/(4 C2), C2=product_(p>2)(1-1/(p-1)²). Indeed divide the Dirichlet series by zeta(1+s)². The quotient converges absolutely in a neighborhood of zero, with value 1/(2 C2). Convolve with the elementary sum of tau(n)/n up to D, asymptotic to log²(D)/2. Changing an odd prime to one root reduces G by at most the factor (p-2)/(p-1) in the sense G_new >= G_old (p-2)/(p-1), by separating multiples of p. This gives the upper bound (8+o(1)) S(h) Z/log² Z, where

    S(h)=2 C2 product_(odd p|hN) (p-1)/(p-2).

Uniformly over the indicated polynomial range, sum_(h<=x,(h,N)=1) S(h)=x+O(P^o(1) sqrt(x)). To see this expand the h-dependent product with squarefree coefficients product_(p|l) 1/(p-2) on odd l coprime to N. Count admissible multiples with error O(2^omega(N)). These coefficients are O(l^(-1+o(1))), and the Euler product for the leading coefficient is 1 because C2 product_(p>2)(1+1/(p(p-2)))=1 and the factors at p|N cancel with phi(N)/N. Partial summation against P/(h log²(P/h)), charging log q<=L, proves (1).

Suppose alternative 1 fails. Factors above P cost at most .001667 P in log mass. Thus the log mass on (P^a,P^b] is at least

    (5/3 - 1.3136 - .00145 - .001667 - o(1)) P.                    (2)

### 2. Cells with two long sides, without short-interval PNT

Set h0=L^-4. Partition the q band into successive intervals (Q,Q+H] with H=h0 P Q/N, clipping the last interval. Use nominal H even on that last interval. In each interval split the primes not dividing N by reduced residue r modulo W. A cell has these primes as one vertex set. The other set consists of positive integers m' in

    [(N-P)/(Q+H), N/Q],    (m',N)=1,    (N-r m',W)=1.

Remove m' divisible by **any** prime of the q interval. This last deletion costs O(H+1) integers if Q²<=N, since the interval length is O(P/Q)<Q. If Q²>N no such multiples exist. In the first case (H+1)/(P/Q) <= h0+Q/P, negligible even after multiplying by L. A cell edge requires ell=N-q m' an odd prime in (w,P], and we keep only deficient rows. The removed multiple condition ensures distinct labels throughout one cell by Euclid's lemma.

The second side has size (1+o(1)) P/(QB), uniformly. Before deletion the interval has length (1+O(h0))P/Q. Inclusion-exclusion costs at most 2^omega(WN)=P^o(1), imposing exactly one forbidden residue at each prime dividing WN. We have W=P^(.00001+o(1)) and B=O(log L) by PNT and Mertens (primes dividing N above w contribute exp(O(L/(w log w)))). The multiples deletion is negligible as above.

Discard cells with fewer than H/(W L^4) prime vertices. The total lost log mass is o(P): at most H/L^4 primes per interval, each contributes O(L P/Q), and sum H/Q=O(L). The lost multiple incidences also cost o(P) by the uniform O(h0+Q/P) bound and sum_(q in band) log q/q=O(L). Rows with ell<=w or ell dividing N cost o(P). Every represented row has all its prime divisors <=P^b since N/P^a<=P^.9999. Deleting nondeficient rows loses o(P): at most one row per base can have a private power, so at most pi(P^b) such rows. Hence (2) persists.

Both sides have size >=P^.000018 for large P and the larger has size >=P^.166, since their product is >=P^(2-K-.00001-o(1)). They each lie in an arithmetic interval of length in steps at most L^5 times their size, with step 1 or W respectively. Define the cell weight

    mu_cell = d (log Q) n m / P.

Then sum mu_cell <= b-a+o(1), by the count of the second side and weighted Mertens over all q. Indeed d=B/L cancels B exactly. The total weight of any edge subset measured by sum log q/P differs by o(1) from the sum over cells of mu_cell times its edge density divided by d. This uses log q=log Q+o(1), and each row gives at most two edges globally since 3a>K.

### 3. Generic tuples

Call an ordered tuple of k distinct members of X regular if for every two entries x,x' the nonzero difference has fewer than

    s=ceil(40 log L/log log L)

distinct prime divisors in (w,L³]. In ANY subset of X of size at least .001 d n, a fraction 1-o(1) of the ordered samples of k entries with replacement is regular. Indeed such a subset has density at least L^-7 in the surrounding arithmetic interval for large P. Fix one sampled entry. A product of s primes under consideration is P^o(1) and coprime to the step, so at most twice the interval length in steps divided by this product can be congruent to that entry. Thus the failure probability for a pair, including repetitions separately, is at most

    1/(.001 d n) + 2 L^7 (sum_(w<p<=L³) 1/p)^s / s! .

The reciprocal sum is bounded by Mertens. Stirling and the union bound over k² pairs prove the claim. This estimate is uniform even for sets selected adversarially after seeing the primes.

### 4. A simultaneous support argument

In one cell count ordered regular k-tuples of X with a marked common neighbor in Y. In any subgraph of density >=1.04 d this count is at least

    (1-o(1)) m (1.039 d n)^k.

In fact ignore Y vertices of degree below .001 d n, losing at most .001 d n m edges. Apply §3 in the remaining neighborhoods and Jensen to their kth powers, including zeros for ignored vertices. The contribution of tuples with common degree less than (B) is bounded by n^k (1.03 d)^k m. Hence the count for tuples satisfying (B), with the marked neighbor, exceeds m (1.038 d n)^k for large P.

Iteratively remove any edge failing (A), counting only regular tuples satisfying (B) in the current graph. Conditions are monotone under adding edges. The graph consisting of removed edges has density below 1.04 d. Indeed if it had higher or equal density, charge each of its rich marked configurations to the first deleted edge **of its marked star**. At that time the full marked star is still present. Its other common neighbors in the deleted graph might already have lost an edge. To handle this issue, use the following threshold argument in deletion order.

For each fixed ordered regular tuple, list all common neighbors in the deleted graph by the time of the first deletion in their respective stars. Except for the last ceil((1.03 d)^k m) neighbors, each such star still has at least (B) common neighbors at that first deletion. Thus at most n^k ceil((1.03 d)^k m) marked configurations are unchargeable. The rest number at most

    n m k (1.035 d n)^(k-1)

by (A) at deletion, allowing k positions for the first-deleted edge. These two upper bounds sum to o(m(1.039 d n)^k), because k grows faster than log L, 1/d<=L, and m(1.03 d)^k>=P^(.006+o(1)). This contradicts the lower bound in the removed graph. Ties can be settled by deleting one edge at a time.

Consequently the total removed log mass is at most (1.04(b-a)+o(1))P. By (2) the remaining log mass exceeds .0037 P. Each row gives at most two edges, each of weight at most L. Thus more than .0018 P/L distinct rows survive. Every surviving edge has the required tuples and their common degree exceeds P^.005 for large P. Taking a subset of the common neighbors including the marked one proves the grid assertion. The exact identity

    (N-q m)(N-r n)-(N-q n)(N-r m) = N(q-r)(n-m)

holds on every two-by-two subgrid. The prime labels are constrained by a common height, not independent samples.

### 5. Local correction

Here is an explicit comparison for each regular tuple, independent of whether a prime-tuple asymptotic is true. At primes dividing WN the cells already avoid zero labels. For p>w not dividing N let nu_p be the number of distinct nonzero residues among the k entries of X. The forbidden values of a common neighbor modulo p are N/x for these residues. In the residue model use p choices for an integer neighbor and p-1 for a prime neighbor. Write e=0 or 1 respectively and define

    S_X = product_(p>w,p not dividing N) (1-nu_p/(p-e))/(1-1/p)^k.

For large P, k/w tends to zero. Taylor expansion bounds the absolute log of the product by

    sum_(p>w) (k-nu_p)/p + O(k²/w).

A lost residue is explained by a zero entry modulo p or an equal-residue pair. An individual entry contributes O(L/(w log w)) to the reciprocal sum of its large prime divisors. Each difference contributes at most s/w from (w,L³] and O(L/(L³ log L)) above. Consequently the total is

    O(k L/(w log w) + k² s/w + k²/(L² log L) + k²/w) = o(k).

This also justifies convergence for each tuple. Therefore (1.03 d)^k m >= 1.02^k S_X d^k m eventually. No uniformity of actual primes in these residue classes is inferred.

## First unsupported estimate / gaps

A sufficient next estimate is that the sum over cells of log Q times the number of edges satisfying (A) with (B) in the original graph is <.0037 P with fixed slack, uniformly in N. Under that estimate alternative 1 follows. Neither the local calculation nor an ordinary fixed-order tuple sieve proves it. The order k grows, the intervals are short, and even the prime counts in the cells are allowed to be irregular. Independent audit of the argument is requested. The threshold P0 is not computed.

## Quantitative gain (or quantified obstruction)

The two-sided degree condition in the earlier core is replaced here by common neighborhoods for an unbounded number of vertices and an exponential excess over a congruence-corrected reference. This is a different graph: one side is the full cofactor, and there is no assertion that it is prime. The result does not require the proposed two-prime envelope #75. In particular it does not claim the same grids inside its smaller two-prime graph. It leaves Mur II and Goldbach open.

## Next action

Bound the upper tail of the common-neighbor count on regular tuples, keeping the product labels and the common shift. The companion tests check rational margins, 4096 small graphs and exact label identities. The Lean component checks finite algebra only.
