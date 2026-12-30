# Wall II / the raw (3,4) gate fails even after discarding small excesses

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `4e035df190188dc419bc5756a205a6069c175164`. Certificate `3f8570301d101b910d737d30338e71c2ec6d3100`.
- **Task ID:** issue #1 / Wall II / fixed multiplier / degree-seven remainder
- **Status:** proposed unconditional obstruction and short-interval mean estimates, independent review pending. The pointwise signed estimate remains open. Ineffective starting height.
- **Assumptions:** Montgomery and Vaughan, *Multiplicative Number Theory I. Classical Theory*, §11.3, Corollary 11.19 (Siegel–Walfisz, in its prime-counting form by partial summation). Mertens' reciprocal-prime and product formulas as displayed in [Garcia and Lee, §1, first display](https://arxiv.org/pdf/2007.10313#page=1). Elementary Dirichlet approximation, orthogonality and Fourier inversion. The needed bilinear minor-arc bound is proved here.
- **Dependencies:** [Source §§1–4](chatgpt-2026-12-27-cross-pair-triple-score.md) for notation and motivation. Only the application to L in §5 uses the source's sieve bounds. The obstruction and averages are independent of the DHR and switched estimates. [Standalone integer certificate](../scripts/chatgpt_signed_split_average.py).

## Statement

Fix an odd prime m and a fixed real A>=0. Put h=log X, H=floor(X/h^3), z=(2X)^(1/18). Let I be any interval inside [X,2X) of length Y>=X/h^A. Sum over even N in I with m not dividing N and, if m=2 mod 3, with 3 dividing N. For a prime H/2<ell<=H in the class N mod m, let

    q=(N-ell)/m,    r=N-q,    E={labels with ell*q*r squarefree and qr z-rough}.

Here z-rough excludes primes strictly below z. Let J_N comprise those rows of E whose unordered degrees are (3,4). As in the source, B_N=((li(H)-li(H/2))/phi(m)) times the product of 1-g_N(p) for primes p<z. At m use g_N(m)=2/m. Elsewhere g_N(p) counts distinct nonzero residues among N and (1-m)N modulo p, divided by p-1.

Use t=log p/h on prime factors of qr, mark t<=.14, let n count all marks and put d(t)=(.12-t)/.38. Write

    K(t,u)=min(.17,2/19+d(t),2/19+d(u),1/19+(d(t)+d(u))/2),
    P=sum of K over marked cross pairs (one factor from each side),
    Z=R-b=48/19 - sum (1-t/.38)_+ + P - .0041 binom(n,3),
    [F]_I = (sum_N sum_{J_N} F)/(sum_N B_N).

For all sufficiently large X depending on m,A, uniformly over I,

    .12594 < [1]_I < .13351,         [1_{Z>0}]_I > .04001,
    [1_{Z>.04}]_I > .03656,         .01043 < [Z_+]_I < .01923,
    [Z]_I < -.00721.                                                (1)

Thus in every such interval some admissible N has more than .03656 B_N rows with Z>.04. Even this restricted count exceeds the source's proposed raw-count target .02618*19/15 = .03316133... . This refutes that uniform sufficient condition, including a version counting only Z>0. It does not refute the target restricted to hypothetical heights with L=0. Neither upper mean in (1) is a uniform upper bound at individual N.

## Proof or derivation

### 1. Local normalization

Write c=m-1 and define the absolutely convergent singular product

    S = product_{p|c} p/(p-1) times product_{p not dividing c} (1-1/(p-1)^2).

The factor 2 is included in the first product. Average 1-g_N(p) over N mod p, including the admissibility indicator at the primes where it applies. The result is 1-1/p for p|c, (1-1/m)(1-2/m) at m, and 1-2/p otherwise. Indeed at 2 only the zero class survives. At 3 with m=2 mod 3 only the zero class survives and its weight is one. At m the nonzero classes each have weight 1-2/m. For other primes outside cm there are two distinct nonzero classes to avoid when p does not divide N.

These averages multiply with negligible error even though the full period exceeds Y. Outside the fixed primes dividing 6mc expand each factor as

    (p-3)/(p-1) + (2/(p-1)) 1_{p|N}.

Sum each term over the fixed residue classes modulo rad(6mc) by CRT. The absolute coefficients sum to one, so the total interval endpoint error is O_m(1). The product of local means equals the truncated S times phi(m)/m times the square of the Mertens product. Consequently

    sum_N B_N ~ Y H S (18 exp(-gamma))^2 / (2m h^3).               (2)

### 2. Distribution of the two lists of exponents

For k=3,4 use the ordered simplex

    1/18 <= t_1 <= ... <= t_{k-1} <= t_k = 1-sum_{i<k} t_i,
    dD_k = dt_1 ... dt_{k-1}/(t_1 ... t_k).

For a bounded Riemann-integrable test on the two lists (first the degree-three list, then the degree-four list), with a bounded extension continuous almost everywhere on the limiting domain in the ambient coordinates, the limiting normalized sum is

    2 (exp(gamma)/18)^2 integral F dD_3 dD_4.                      (3)

We prove this first on boxes in the first k-1 coordinates. The largest exponent equals 1 minus their sum up to O_m(1/h) since both integers have size comparable to X. Thus continuous tests and tests cut by finitely many null boundaries follow by approximation. For the strict inequalities in (1) we use interior lower cells directly, requiring no continuity assumption at a score level.

In one orientation the equations are r=cq+ell, N=mq+ell. With all factors >=z and ell>3,m the admissibility conditions follow automatically. In particular if m=2 mod 3 then r=q+ell mod 3 and the nonzero residues q,ell must coincide. Cross-gcd failures imply ell divides q (use ell coprime to c), costing O_m(H(X/H+1)) pairs. Count strictly ordered primes within each side, so internal squares are absent.

Partition (H/2,H] into J=ceil(h^(A+2)) equal pieces. For each piece freeze ell at its midpoint in the constraint mq+ell in I, giving a q interval Q of length Y/m. The error, by counting integers, is O_m(H(H/J+1)), negligible against YH/h^3. Take a fixed r interval [X/(4m),3X] containing all possible cq+ell for large X. Denote the ell piece by U. We show that each rectangle contributes, for fixed exponent boxes B_q,B_r,

    (S D_{k_q}(B_q) D_{k_r}(B_r) + o(1)) |Q| |U| / h^3.          (4)

Here D_k(B) denotes the measure of B under dD_k. The error is uniform in the location of Q,U. Summing and using (2) gives (3), the factor two coming from the orientations for the symmetric tests used here.

### 3. Circle estimate for (4)

Integrate the product of three exponential sums over the unit circle, at frequencies c alpha for q, alpha for ell, and -alpha for r, using e(x)=exp(2 pi i x). For a product variable v in its interval, write v=P_0 p where P_0 is the product of its first k-1 ordered primes satisfying the box, each >=z. The last prime p exceeds the largest prime factor of P_0. All coefficients in each full sum are at most one.

Set D=ceil(h^(20A+100)). Major arcs have reduced denominator d<=D and |alpha-a/d|<=2D/X, and are disjoint eventually. On their complement Dirichlet approximation gives D<d<=X/D and |alpha-a/d|<=1/d^2 (use floor(X/D) as the approximation parameter). Split the r sum into dyadic rectangles P_0 of size M and p of size T, MT comparable to X. Both variables are at least a constant times X^(1/18). Apply Cauchy in the outer p variable. After squaring, enlarge this outer sum to all integers in its dyadic interval. For each pair of products the allowed p now form an interval, since the last prime only has to exceed both largest factors and satisfy the two product-interval constraints.

The product coefficients have modulus at most one by unique factorization. The geometric sum bound gives for the square of the block

    << T M (T + sum_{1<=j<=2M} min(T,1/||j alpha||))
    << T M (T + (1+M/d)(T+d log(2d))).

Indeed in blocks of length floor(d/2) the fractional parts are separated by at least 1/(2d), by the approximation. Divide by (MT)^2 and use d<=X/D. Summing even O(h^2) blocks costs at most O_m(X h^3/sqrt(D)) for the r sum, absorbing power savings. Parseval and Cauchy give O(X) for the L1 norm of the product of the other two sums, since c is a nonzero integer. Thus the minor arcs are o(|Q||U|/h^3), as |Q||U| is at least a constant times X^2/h^(2A+5).

On a major arc write beta=alpha-a/d. For a product variable with frequency multiplier b'=c or -1, the sum is

    c_d(b'a)/phi(d) integral u(v) e(b' beta v) dv + O_{m,A,C}(X h^(-C)),
    u(v) = 1_{v in interval} sum_{P_0} 1_{v/P_0 > largest prime of P_0}
                                      / (P_0 log(v/P_0)),

with summands evaluated only on their support. Here c_d is the Ramanujan sum and C can be arbitrarily large. Indeed all primes in P_0 are units modulo d and multiplication by P_0 permutes the units. Apply Siegel–Walfisz to the last prime in each reduced class, then partial summation. Its relevant endpoints are comparable to X/P_0 and at least a constant times X^(1/18) whenever the interval is nonempty. The losses d and 1+X|beta| are only powers of h, and sum 1/P_0 is bounded by Mertens. The same argument for ell uses b'=1 and u(v)=1_U(v)/log v. Choose C sufficiently large since the total length of the arcs is O(D^3/X).

For each product variable, h u(v) tends uniformly inside the interval to the stated box mass. In fact the reciprocal-prime measures in log coordinates converge to dt/t by Mertens, with diagonals of vanishing measure. The cutoff for the largest exponent moves by O_m(1/h), across a hyperplane of measure zero. The remaining factor h/log(v/P_0) tends uniformly on the support to 1/(1-sum t_i), with denominator bounded away from zero. Also u has total variation O_m(1/h), by summing the variations of the truncated decreasing terms. For ell the corresponding limiting mass is one.

The rational multipliers summed at denominator d give

    mu(d)^2 c_d(c)/phi(d)^2.

Indeed the ell and r factors each give mu(d), and there are phi(d) reduced numerators. Their series converges absolutely to S. Extend the beta integral to the line: the two product transforms are O_m(1/(h|beta|)) by bounded variation and the ell transform is O(|U|/h). The tail is O_m(X|U|/(D h^3)). Fourier inversion now integrates u_q(v) u_ell(w) u_r(cv+w) over Q times U. The r interval contains the image, so the uniform limits prove (4).

### 4. Certified constants

On the limiting simplices put e=sum(t-.38)_+ over both sides. Then

    Z_0=15/19-e/.38-.0041 binom(n,3),     Z_lim=Z_0+P.

For actual exponents the same expression needs the additive correction log(qr/X^2)/(.38 h), uniformly O_m(1/h). Mark boundaries are null sets. In particular it would be incorrect to insert the limiting expression as an exact finite-height identity.

The linked script uses T=450 and mesh cells indexed by the lower integers of the k-1 sorted small coordinates. With top=T-sum(indices), bot=top-k+1, the last coordinate lies in [bot/T,top/T]. Keep top>=last index for upper bounds, and require bot>=last index+1 for lower bounds. The largest coordinate cannot be marked. Divide by the factorials of multiplicities of equal indices within a cell. The integrand and the bounds used are symmetric under these internal permutations. For index a, convexity bounds the integrated reciprocal below by 2/(2a+1) and above by (2a+1)/(2a(a+1)). Bound the last reciprocal by T/top and T/bot and round each mass outward at scale 10^16.

The two histograms for each side use the mark count and the upper or lower endpoint bound for e in grid units. The interior masses with the lower score Z_0 give the strict count lower bounds and the positive-part lower bound, since K>=0. Strictly qualifying cells have fixed positive slack, so the vanishing exponent errors do not affect the lower limits, apart from null boundaries. For the positive-part upper bound use P<=.17 i j where i,j count marks on the two sides. For the signed upper bound integrate the positive part of Z_0 using outer cells and its nonpositive part using interior cells. Add the pair integral using the product of the two outer marked-coordinate histograms with K at lower endpoints, since K decreases in each variable. This product is warranted by (3) only after averaging.

Finally 1.780<exp(gamma)<1.782 follows in the script by bounding gamma between H_2000-log(2001) and H_2000-log(2000) with H_2000 the harmonic sum, using the exponential Taylor series with a geometric tail. All comparisons for (1) use integers or fractions. Run `python3 research/scripts/chatgpt_signed_split_average.py`. Rounded diagnostics in statement order (raw lower, raw upper, positive count, count above .04, positive lower, positive upper, signed upper) are

    .125941679, .133508628, .040010508, .036563904,
    .010433078, .019223769, -.007211478.

Separate checks compare the local factors for seven m and eleven primes including overlaps, and enumerate X=100000, m=3, H=65. Of 1751 rows of type (3,4), 1395 had positive excess. No discrepancy in the finite score correction exceeded 1e-12. These tests do not certify an asymptotic estimate. No local Lean executable was available.

## First unsupported estimate / gaps

### 5. What would actually suffice

In the source's pointwise inequality (2) replace the last term by Z times the indicator of J_N. On J_N this gives equality since D=0. Off J_N nothing changes. Thus, subject to the source's lower bounds, with L_N counting rows of total degree at most six,

    liminf_X inf_N ((48/19)L_N + sum_{J_N} Z)/B_N > .02618.

A sufficient estimate is a uniform upper bound below .02618 on the **signed** sum divided by B_N, even just along heights with L_N=0 to exclude that case. The mean in (1) gives no such bound on this exceptional set. At a single N the two product sides no longer have the two free summation variables used in §3.

## Quantitative gain (or quantified obstruction)

The proposed unweighted cap is impossible for every fixed odd prime multiplier, even after deleting all rows with Z<=.04. In contrast the clipped mean lies more than .00695 below the target, and the signed mean more than .03339 below it. This isolates a required deviation from the signed mean at any putative L_N=0 height, conditional on the source estimates. No implication for binary Goldbach or Lemma Ω follows from the averages alone.

## Next action

At fixed N keep the negative part of Z_0 in the degree split. Seek a one-sided deviation bound for the signed sum, or a joint bound with the earlier sieve slack at heights with L_N=0. A uniform small raw count, even restricted to Z>0, cannot supply this step.
