# Wall II / one infinite set with prescribed missing sums and a multiplicative test at 3p+3

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source e8e9033e14732b7aea9079e882c90dc3dcd4ce0e. [Diagnostics](../scripts/chatgpt_same_set_reflections.py) d8f1685d3ff8cd19ad9ca585e87ecc22a218a93b.
- **Task ID:** issue #1 / Wall II / primo-radius, pointwise transfer at the designated reflection
- **Status:** proposed unconditional countermodel theorem and a quantitative test separating it from primes. Independent review pending. No claim of priority, no Lean verification and no counterexample to Goldbach.
- **Assumptions:** [Temmel, Shearer's measure and stochastic domination of product measures, §3, (8)–(10)](https://arxiv.org/pdf/1105.1683#page=5) for the construction, proved here in the range used. Classical Mertens estimates as in [Garcia–Lee, §1, p. 1](https://arxiv.org/pdf/2007.10313#page=1). For the mixed test and the supply of prime labels, Bombieri–Vinogradov in the maximal form of [Sedunova, Theorem 1.1, p. 636](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1098.pdf#page=3), including the modulus one consequence. Elementary inclusion-exclusion, CRT, independent products and the first Borel–Cantelli lemma. No RH or EH assumption.
- **Dependencies:** [One-sided window, §§3–5](chatgpt-2026-12-28-primo-radius-one-sided-window.md) motivates the question. Its estimates are not inputs. [Neighbouring heights](chatgpt-2026-12-27-primo-radius-neighbouring-heights.md) explains the choice of offsets.

## Statement

Can one evade the preceding obstruction by using the same sequence on both sides, testing many translation correlations and requiring the correct mixed correlations with genuine primes? The following construction still permits missing sums. It also gives a test which detects the substitution.

Write h(x)=log x, u(x)=log log x. Choose either of the two functions

    b(x)=u(x)^4                 or                 b(x)=h(x)/u(x)^2.

Take sufficiently large integer scales X_j with log X_{j+1} >= (log X_j)^3. Prescribe ANY sets of even integers

    F_j subset [3X_j,4X_j],     |F_j| <= b(X_j)/(100 u(X_j)),     F = union F_j.

There exists a **single** set A of positive integers, with V(n)=1_A(n) log n, having the following properties. Write L(n)=log n on primes, zero elsewhere.

1. No element of F is in A+A, allowing equal summands. Every sufficiently large even integer outside F is in A+A. For large n in A, writing Z for the dyadic left endpoint of its block [Z,2Z), n has no prime divisor below exp(h(Z)/b(Z)).
2. At each scale one can also prescribe up to floor(log X_j) pairs of genuine consecutive primes p,P in [X_j,1.2 X_j] of gap <=log² X_j and keep them consecutive in A. In particular, one may choose an unbounded number of such p per scale and include 3p+3, 3p+5, 3p+7 for each in F_j within the stated budget. For these heights the multiplier-three alternative q+3r, q>=3 and r>=P, is impossible by size (3+3P>=3p+9).
3. **Uniform affine correlations.** For any fixed 0<δ<1, large integer X, interval I of H>=X^δ consecutive integers in [1,X], take 1<=k<=floor(u(X)) distinct primitive integer affine forms f_i(t)=a_i t+c_i with a_i nonzero, |a_i|,|c_i|<=X² and f_i(I) in [1,X]. Primitive means gcd(a_i,c_i)=1. Exclude systems containing a pair with f_i+f_j identically in F. Then for every fixed B>0, uniformly,

       sum_{t in I} product_i V(f_i(t)) = H S(f) + O_{δ,B}(H/log^B X),       (1)
       S(f) = product_l (1-ν_l/l)(1-1/l)^(-k),

   where l runs over primes and ν_l counts the distinct roots mod l of the product. In particular there is no excluded system of distinct translations t+c_i. The same is true for any collection of positive slopes. An excluded system has identically zero product.
4. **Progressions.** For every fixed 0<ξ<1 and B>0,

       sum_{d<=X^ξ} max_{(a,d)=1} max_{J interval in [1,X]}
          |sum_{n in J, n=a mod d} V(n) - |J|/φ(d)| <<_{ξ,B} X/log^B X.       (2)

5. **Mixed tests.** For every sufficiently large prime p and every even 3p<=N<=4p put Q=(p/2,p], M=(p/2)S(t,N-t), u=log log p. For either ordering (T,U)=(V,L) or (L,V),

       sum_{q in Q} T(q)U(N-q) = M + O_B(p/log^B p).                         (3)

   If the argument of V is further required to have **no** prime divisor in

       D_p = (p^(1/u³), p^(1/u²)],

   the sum in (3) becomes

       (1+o(1)) M/u,                                                        (4)

   uniformly in N. Thus a fraction 1-(1+o(1))/u of each mixed weight has a divisor in this band on the artificial side. For the genuine prime weight that fraction would be zero whenever the denominator is positive. In particular both mixed tests (3) succeed even at every prescribed 3p+3 where V paired with itself gives zero.

Section 7 gives an alternative with a smaller budget and a higher cutoff, where the divisor restriction in (4) removes nothing. The quantifiers give one A for the entire prescribed data and all fixed exponents. They do not give a single A independent of the choice of F. These conclusions do not impose the divisor identities of the prime indicator on A.

## Proof or derivation

### 1. Reflection graph and the forced labels

For each X=X_j put T=ceil(exp(h(X)/u(X))). The blocks [T,4X] are disjoint by the growth assumption. In this block forbid all midpoints N/2 and all N-v with N in F_j and 1<=v<T. This deals with loops and with every possible earlier summand, without looking at earlier random choices.

Force the listed prime endpoints into A, omit all integers strictly between consecutive endpoints of each listed pair, and omit all reflections N-v of forced endpoints v about the prescribed sums. These prescriptions are consistent. Genuine consecutive pairs have no endpoint inside another gap. Forced endpoints sum to at most 2.4X, and neither a midpoint nor a partner of a number below T can be forced. No forced endpoint in a later block can affect an earlier sum. The number of deterministic changes at this scale is O(T log X + log³ X), all at positions >=X. Hence there are X^o(1) changed positions up to any large X, using the growth of scales. We also set a fixed finite initial segment to zero. Forced primes satisfy the roughness condition.

On the remaining vertices of [T,4X] put a simple edge between v,w whenever v+w belongs to F_j. Degree is at most |F_j|. No other edges are needed. The unforced vertices outside the blocks are isolated. At each free vertex n with Z<=n<2Z, Z a power of two, set

    R_Z=exp(h(Z)/b(Z)),    ρ_Z=product_{l<R_Z}(1-1/l)^(-1),
    C(n)=ρ_Z 1_{n has no prime factor below R_Z},    s_n=C(n)/log n.

Thus s_n<=3/b(Z) eventually by Mertens. In a reflection block b(Z)>= b(X)/(2u(X)) eventually, since Z>=T/2 and Z<=4X. Hence for maximum degree Δ>=1 we have Δ max s_n <=6/100<1/4. The initial cutoff makes all probabilities valid. There are enough prime labels to make the choice in part 2 by the prime number theorem: there are ≫X/log X consecutive pairs in this interval and at most O(X/log² X) gaps longer than log² X. For example, take floor(b(X)/(300u(X))) such pairs and the three offsets each.

### 2. Exact moments with forbidden edges

In a finite block prescribe joint inclusion probability for each vertex set D equal to product_{v in D} s_v if D spans no edge, and zero otherwise. Here are details ensuring positivity. For a vertex set B define

    Z(B) = sum_{D independent in B} (-1)^|D| product_{v in D} s_v.

For Δ>=1 put x=1/(2Δ). Induct on |B| to show Z(B)>0 and Z(B)/Z(B-v)>=1-x for v in B. The recurrence

    Z(B)=Z(B-v)-s_v Z(B minus the closed neighbourhood of v)

and at most Δ successive removals in B-v bound the ratio from below by 1-s_v/(1-x)^Δ >= 1-x. Indeed (1-x)^Δ>=1/2. Start with Z(empty)=1. Inclusion-exclusion gives the probability of exactly D for independent D as its prescribed moment times Z of the complement of its closed neighbourhood. All other atoms are zero. These probabilities sum to one by inversion. Use ordinary independent Bernoulli variables for isolated vertices and independent products across blocks.

The moment formula also gives independence of random vectors on disjoint vertex groups with no connecting edge, by inclusion-exclusion. It is this property that allows uniform tests of many forms despite the zeros at F. The construction has now excluded every sum in F.

### 3. Concentration simultaneously over tests

Below put h=log X and u=log log X. For a fixed affine test, two parameter values can interact only if their lists of free vertices overlap or have a connecting edge. Every vertex <=X has degree O(h): if a block has a nonempty prescription, a vertex <=X in it has log X_j / u(X_j) <= h, hence log X_j <= 2h log h eventually and |F_j|<=O(h). Each form is injective. Thus at most O(k²(1+h)) other parameters interact with each parameter. Greedily color this graph in D=O(1+k²(1+h)) colors. The summands within each color are jointly independent, even if vertices within a summand interact.

With 0<=summands<=h^k, the probability of total deviation greater than H^(2/3) is bounded by

    2D exp(-H^(1/3)/(2 D² h^(2k))).

Indeed apply the exponential moment bound for a centered variable bounded in absolute value by B, E exp(tY)<=cosh(tB)<=exp(t²B²/2), in each color with threshold H^(2/3)/D and at most H terms. For H>=X^δ this probability remains summable over X after a union bound over exp(O((1+u)h)) systems and intervals. Include also the polynomially many mixed tests in (3),(4) with p comparable to X, deterministic L and the deterministic divisor mask. Their summands are bounded by h² up to a constant and only one argument is random. Borel–Cantelli and intersection over positive rational δ give a common realization. Fix it throughout. There is no passage from a probability-one statement about this model to a statement about primes.

### 4. Computing the affine means

Discard parameters where a form is <=X^(δ/2), hits a changed position, equals another form or forms a forbidden sum with another. Each equality of values has at most one solution. An identically forbidden sum was excluded, so each pair costs at most |F intersect [1,2X]|=X^o(1) parameters for the last condition. The total discarded is O(k X^(δ/2))+X^o(1). On all other parameters the expected product equals the product of C values by §2. Reinstating discarded parameters in the C sum costs at most X^(δ/2+o(1)), also bounding the error in the original expectation. For small form values take C bounded, for instance zero below the initial cutoff.

Restrict again to all values >X^(δ/2) and partition into O(1+kh) intervals of fixed dyadic blocks for each form. The omitted length is O(k X^(δ/2)). On each piece write R_i for its cutoffs, with

    exp(u²/2) <= min R_i <= max R_i <= exp(O_δ(h/u^4)).

For each prime l forbid roots of just those f_i with l<R_i, counting ν'_l distinct classes. Use adjacent Bonferroni truncations at m=ceil(u^(5/2)) and m+1 primes. All moduli d used are <=(max R_i)^(m+1)=X^o(1). By CRT the rounding error per d is at most k^(m+1) before normalization. The total rounding over all pieces is X^o(1), even after multiplying by product ρ_i <= exp(O(u²)). By primitivity each form has at most one root per prime. Thus the discrepancy between the two truncated densities is bounded by

    (sum_l ν'_l/l)^m / m! <= (O(u²))^m / m!,

for large X, using Mertens and the elementary symmetric sum bound (the m+1 bound is even smaller). This beats exp(-C u²) for every fixed C.

The resulting normalized local factors agree with S(f) below min R_i. At larger primes, exceptions to distinct simple roots divide

    D_f = product_i a_i times product_{i<j}(a_i c_j-a_j c_i).

This is nonzero since proportional primitive forms are equal or negatives and negative pairs cannot both be positive. There are O(k²h) distinct prime divisors. At l>=min R_i the log of either normalized local factor is O(k/l) at exceptions and O(k²/l²) elsewhere by cancelling the first order term for the active forms. The total log error is O((k³h+k²)/min R_i). Both products are <=exp(O(k log u)) by bounding the factors up to h^4 by the Mertens product to power k and using the same tail analysis above h^4. A zero factor is shared below min R_i and then both products vanish. The absolute difference is therefore O_B(h^(-B)) for every fixed B. These estimates, including the omitted length times S(f), prove (1).


### 5. Consequences of (1)

At large even N outside F use (t,N-t) on N/4<t<=N/3 with X=N. Its singular series is

    S_N = product_{l|N} l/(l-1) times product_{l not dividing N} (1-1/(l-1)^2)
        >= 2(1-π²/24)>1,

by bounding the sum of inverse squares of l-1 over odd primes by the sum over all positive even integers. This gives a pair. For (2), parameterize the progression inside J by t=1,...,H with slope d and primitive intercept. Its singular series is d/φ(d). For H>=X^δ, (1) bounds the discrepancy by O_B(H/log^B X + d/φ(d)) including rounding. For smaller H use O((X^δ+1)log X), since d/φ(d)<<log X by Mertens. Sum with δ=(1-ξ)/2, using H<=X/d+1 and increasing B in (1). This proves (2), which is an estimate for V on reduced classes only.

In particular the previous local mean-square criterion also survives substitution on **both** sides. For 2U<=N<=U^K with any fixed K>1 and N even outside F, apply (1) with X=ceil(U^K), δ<1/K to U/2<t<=U, absorbing a rounding error O(S_N). The error from (U/2)S_N is O_{B,K}(U/log^B U). Up to U^K there are O_K(log² U) forbidden heights by the scale separation and budgets. Since S_N<<log N, their squared contribution is O_K(U² log^4 U). Thus on every interval of Y>=U^ε such heights (length counted before restricting to even integers), for fixed ε>0, the mean-square sum is O_{K,ε,B}(Y U²/log^B U). This is a model statement only.

### 6. Real primes in either slot and the surviving fraction

Let n be the argument of V, so N-n is the true prime argument. Its range is either Q or N-Q, of length p/2, contained in [p/2,4p]. Replace V by C in the expectation at cost p^o(1) from deterministic changes, including their logarithmic weights. Cut the interval into O(1) dyadic pieces. On a piece of cutoff R and normalization ρ, the sieve set of primes is

    E = {l<R}                       for (3),
    E = {l<R} union D_p             for (4).

These are disjoint components in (4) because log R << (log p)/u^4. In either case sum_{l in E} 1/(l-1) = O(u). Use adjacent Bonferroni orders m=ceil(u^(3/2)) and m+1. The products d used are <=p^((m+1)/u²)=p^o(1). For d|n, N-n is in class N mod d. Nonunit cases are empty since the true prime is >=p/2>d for large p. For unit cases apply maximal Bombieri–Vinogradov at 4p, taking differences at the endpoints. Each squarefree d occurs once per truncation per piece. The total absolute error for replacing the progression sums by length/φ(d) is O_B(p/log^B p) with arbitrary B. Removing proper powers costs O(p^(1/2+o(1))) in aggregate, and endpoint rounding O(p^o(1)). The density tail (O(u))^m/m! beats every power of 1/log p, absorbing also ρ<<log p.

The normalized density is therefore

    ρ product_{l in E, l not dividing N}(1-1/(l-1)).

For (3) this equals S_N(1+O(log p/R)) by the same two-form tail computation as in §4. For (4) multiply it by

    product_{l in D_p, l not dividing N}(1-1/(l-1)) = (1+o(1))/u.

Indeed for y=p^(1/u³), z=p^(1/u²), replacing each factor by 1-1/l costs relative O(1/y) in total and restoring the primes dividing N costs O((log p)/y). Mertens gives (1+o(1))log y/log z. Sum the pieces, use §3 with X=4p, and recall S_N>1. This proves (3)–(4) for both orders, including the designated heights.

### 7. The band test can itself be passed

A third version is useful to delimit the preceding discriminator. Prescribe |F_j|<=u(X_j)/400 with the same hypotheses, take b(x)=u(x)²/4, and restrict k in (1) to floor(sqrt(u(X))) or less. Then properties 1–4 and (3) continue to hold, while the restricted sum in (4) is **exactly the unrestricted sum**. Indeed, for all dyadic blocks meeting [p/2,4p] the new log R is (4+o(1)) log p/u². Every element there in the new support is already free of factors in D_p. This includes the forced prime endpoints.

For detail, in §1 the lower bound b(Z)>=b(X)/(2u(X)) still holds, and the new budget equals b(X)/(100u(X)). Sections 2 and 3 are unchanged. In §4 take m=ceil(u^(7/4)). The maximum log R_i is O_δ(h/u²), so the retained moduli are X^o(1). The reciprocal sum is now O(u^(3/2)) and the normalization is at most exp(O(u^(3/2))). The factorial tail beats its product with every fixed log power, and the old lower bound on min R_i is still valid. In §6 for (3), m=ceil(u^(3/2)) still gives moduli p^o(1) since log R=O(log p/u²). This proves the modification without asserting (4) for this version. Infinitely many prescribed 3p+3 targets can therefore remain absent even under this stronger support requirement.

## First unsupported estimate / gaps

The graph excludes only membership pairs in a constructed set. It cannot enforce primality. In fact (4) identifies a constraint from the multiplicative structure that it violates almost everywhere in the mixed measure. Applying (4) with a true prime replacing V would presuppose an estimate not proved here. The normalization 1/u is specific to these artificial weights and this band.

Returning to either of the original two cutoffs, for real primes at N=3p+3 the open input is still a pointwise lower bound. With C as in §1, §6 gives sum over Q of C(q)L(N-q) = M+O_B(p/log^B p). It would suffice to show, for some fixed c>0 at all large prime p,

    sum_{q in Q} (L(q)-C(q)) L(N-q) >= -(1-c) M.

The contribution from q with a divisor in D_p is already -(1-(1+o(1))/u)M by §6, since L(q)=0 there. Thus the no-divisor part would have to recover a positive constant times M. This is a quantitative localization of the deficit for this normalization, not a bound on that recovery. The rank condition outside Q and the remaining bands of Wall II are distinct issues.

## Quantitative gain (or quantified obstruction)

The earlier obstruction changed one argument at a single height. Here a fixed infinite sparse support on both sides can miss precisely the prescribed even heights up to finitely many exceptions, while keeping all the tests above. With b=h/u² the budget per scale is floor(h/(100u³)). With b=u^4 it is floor(u³/100), with the stronger roughness threshold exp(h/u^4) on the dyadic block. The model passes (2) at every fixed level below one and (1) for growing tuple length, including every translation pattern in range. In particular mere equality of the input sequences, true prime labels and strong translation information do not force the designated reflection.

Finite checks in the linked script used inclusion-exclusion on all 16,384 subsets of a 14-vertex graph, giving 696 positive atoms, and recovered all moments exactly. Dropping the smallness hypothesis can fail already on a three-vertex path at marginal 2/5. A toy matching at p=100003, P=100019, N=300012 with wheel 210 and fixed seed gave unweighted counts 0, 687, 608, 1003 respectively for AA, LA, AL, LL on Q. The minimum AA count at the 100 even neighbouring heights tested was 195. This finite toy uses constant marginal 1/4 on eligible vertices, independent choices between edges, and no asymptotic calibration. It illustrates the separation only. Lean and Lake were unavailable.

## Next action

For the genuine shifted prime measure, work on the rows free of divisors in D_p. Test signed divisor weights there with a quantitative gain over M/u, keeping track of how much mass survives when the small-prime cutoff passes p^(1/u²). Section 7 shows why simply requiring the final support to avoid D_p cannot suffice. The mixed main term before pruning cannot be used as a lower bound after primality is imposed.
