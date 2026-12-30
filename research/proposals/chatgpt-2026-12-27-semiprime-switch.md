# Wall II / switching to the semiprime side and a two-sided small-factor criterion

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, fixed multiplier, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `21a51c84a8fa219618e2e65db4e61624a04c3185`. New verifier `a1f986c77814409343fd5de150ea2cc98d8f01fc`.
- **Task ID:** issue #1 / Wall II / separating (2,5) from (3,4)
- **Status:** proposal for an unconditional partial result, independent review pending. A stronger distribution-level implication is explicitly conditional.
- **Assumptions:** The source's DHR inputs, Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, Thm 9.1 and Ch. 6, [Franze–Kao §4, (19)–(23)](https://arxiv.org/pdf/1812.11280#page=5), and the bracket 4.265<=beta_2<=4.267 from [Franze Table 1](https://arxiv.org/pdf/1012.3809#page=2). Classical Bombieri–Vinogradov for primes with arbitrary logarithmic saving up to any fixed exponent below 1/2, including its individual small-modulus consequence, Mertens' product and prime reciprocal theorems, character orthogonality, the primitive Gauss sum identity and Parseval. We give the bilinear distribution argument and mixed Selberg denominator below. No EH, GRH or factorable-sieve hypothesis for the main result.
- **Dependencies:** [DHR score and local normalization](chatgpt-2026-12-27-dhr-joint-band-population.md), [orthogonal square, §3](chatgpt-2026-12-27-root-mesh-negative-singleton-sector.md), [verifier](../scripts/chatgpt_semiprime_switch_certificate.py) importing the [source certificate](../scripts/chatgpt_dhr_joint_band_certificate.py).

## Statement

Fix an odd prime m. Let X<=N<2X with N even, m not dividing N and either 3 dividing N or m not congruent to 2 mod 3. Use H=floor(X/log^3 X), prime labels H/2<ell<=H with ell=N mod m, q=(N-ell)/m and r=N-q. Write E for labels with ell*q*r squarefree and both q,r free of primes below z=(2X)^(1/18). The normalization is

    B = ((li(H)-li(H/2))/phi(m)) V_N(z)

as in the source. All counts below are of labels, uniformly in admissible N for sufficiently large X depending on m. Put k=Omega(qr) and use unordered degree pairs unless a side is specified. Let A consist of rows of E with k<=6 or degree pair (3,4).

**Dichotomy.** Either |A| >= .001 B, or more than .756 B rows of E have degree pair (2,5) and positive score as defined below. In the latter case more than .290 B occur in **each** orientation, and fewer than .248 B rows of E have a prime divisor <= X^.24 on q and a prime divisor <= X^.24 on r. The two divisors must be different. Thus a lower bound .248 B for this joint small-factor event suffices to prove |A| >= .001 B.

**Unconditional restricted populations.** In a (2,5) row write s for the semiprime side, p its smaller prime factor, t=min(.5,log p/log X), and

    e = sum over primes d on the five-factor side of (log d/log X - .38)_+.

For each line separately the union of A and the indicated (2,5) rows has size at least the given multiple of B.

| range of t | upper bound on e | admissible s | coefficient |
|---|---|---|---|
| (.44,.50] | .07 | either | .0015 |
| (.47,.50] | .14 | either | .0014 |
| (.44,.47] | .14 | either | .0014 |
| (.44,.50] | .14 | q only, or r only, as prescribed | .0015 |
| (.38,.50] | .04 | either | .0041 |

For example, in the first line both primes of s exceed X^.44 and every prime of the opposite side is at most X^.45. The second and third lines give disjoint exceptional bins. The cap at .50 includes the O(1/log X) boundary layer possible when s>X. These are separate alternatives, not an assertion of simultaneous membership in all bins. The score does not rule out (3,4).

## Proof or derivation

### 1. A positive score and its maximal value on (2,5)

Use x=.38, h=1-2x=.24, tau=8-2/x=52/19. Define

    W = sum over d prime dividing qr of (1-log d/(x log X))_+,
    S = tau-W.

Repeat §3 of the source at v=18, Y=38000, delta=.49999. The same grid, dimension and weighted BV bounds apply since 18(delta-x)>2. The rational certificate gives lower population coefficient >=.99655526 and upper weight coefficient <=2.46566109, hence

    liminf sum_E S / B >= G = .26175,       limsup |E|/B < 1.006.      (1)

For the latter use the unmarked upper DHR bound F_2(18 delta), bounded above by 1.004700 at the preceding grid point. The normalization is B at v=18 throughout.

By qr<X^2, S<=0 for k>=8. At k=7 a prime side leaves six factors of product <=2X on the other side, giving S<=2-1/x+o(1)<0. In the remaining (2,5) case the five-factor side costs at least 5-1/x+e/x-O_m(1/log X). Using only p on the other side gives

    S <= min(c,(t-h)/x) - e/x + O_m(1/log X),     c=3-1/x=7/19.

Let w(t)=max(0,min(c,(t-h)/x)). Thus S_+ <= w(t)+o(1), and a positive score forces t>.23 eventually. The uniform o(1) terms sum to o(B) by (1).

### 2. Distribution after switching

For each choice s=q or r, and fixed interval J in [.23,.5], count the (2,5) rows with t in J. We shall prove the upper bound

    limsup count/B <= C integral_J dt/[t(1-t)],
    C = 1.782/(18*.24999-1) < .509170.                              (2)

Either convention at interval endpoints is harmless, as follows by enlargement. The same bound holds with any fixed nonnegative piecewise continuous weight by upper sums. We only use finitely many fixed intervals or a fixed partition before taking limits.

Replace the prime-label sequence by products s=pv of two primes, with s in the interval corresponding to H/2<ell<=H. This has length H/(2m), and s is of order X. The other side is N-s. The label L(s) equals N-ms for s=q and ms-(m-1)N for s=r. In both cases L(s)=N mod m automatically. We count ordered products with the first exponent in J, allowing both orders for an upper bound, and allowing p up to sqrt(2X) when J reaches .5. The extra possible range above X^.5 has reciprocal prime mass o(1). The unsifted product count T_J is

    T_J = (H/(2m log X)) (integral_J dt/[t(1-t)] + o(1)).           (3)

Indeed the interval for v has length H/(2mp), with log v=(1-t)log X+O_m(1). The prime number theorem with arbitrary logarithmic savings at both endpoints is uniform since v is at least a constant times X^.5. Sum by Mertens. Endpoint products and the harmless extra layer are included in the same upper asymptotic.

Here is the distribution detail for this switch. For any fixed theta<1/2 and every fixed A_0,

    sum_{d<=X^theta} max_{(a,d)=1} |T_J(d,a)-T_J/phi(d)|
      <<_{m,A_0,theta} X/log^{A_0} X.                              (4)

Use rectangles in p,v with successive endpoints in ratio 1+log^(-K) X, cutting the p endpoints exactly. O(log^{2K+2} X) rectangles suffice. Boundary rectangles contribute only products in strips of total length O_m(X log^(-K) X) around the two s endpoints. Each integer has at most two ordered representations. Trivial progression counting and sum 1/phi(d)<<log X give the claimed negligible error by taking K>A_0+4. One may omit the order condition v>=p throughout.

On a rectangle p of size P and v of size R, PR comparable with X, both sizes >> X^.22. The principal character correction for products sharing a prime with d is negligible: sum_{d<=X^theta,p|d} 1/phi(d) << log X/(p-1), and likewise for v. For nonprincipal characters write d=lf with primitive conductor f>1. The two sums against a primitive character have the extra restrictions (p,l)=(v,l)=1. Use 1/phi(lf)<=1/(phi(l)phi(f)). For f<=log^D X, apply the small-modulus prime theorem with arbitrary log savings to one factor and trivial counting to the other. This follows already from prime BV at the two endpoints after summing residue classes. Removing primes dividing l costs O(log X) terms per sum.

For larger conductors, hold l fixed and group f in [F,2F). Cauchy–Schwarz and the multiplicative large sieve bound the contribution, before the factor 1/phi(l), by

    O( sqrt(PR (P+F^2) (R+F^2)) / F )
      << X/F + sqrt(X)(sqrt(P)+sqrt(R)+F).

For clarity, the large-sieve inequality here follows by expanding primitive character sums into additive sums at reduced fractions a/f via Gauss sums of modulus sqrt(f), then enlarging the character sum to all characters and using orthogonality. With weight f/phi(f) this costs at most the sum of squared additive sums at those fractions. They have spacing >> F^(-2). Averaging the squared trigonometric polynomial on disjoint intervals of length comparable to F^(-2) and adding the integral of its absolute derivative gives O((F^2+P) sum |a_n|^2) by Parseval and Cauchy–Schwarz for a sum supported up to O(P). The restriction by l is absorbed in the coefficients. The R estimate is identical.

The last two types of terms have power savings since P,R << X^.78 and F<=X^theta. The first saves arbitrarily many logs on choosing D after K and A_0. Summing the dyadic blocks and the logarithmic cost of l proves (4). The same assertion with weight 6^omega(d) follows from Cauchy–Schwarz, the trivial O_m(X/phi(d)) error and sum 36^omega(d)/phi(d) << log^36 X. This proves only the level below 1/2.

### 3. Local factors and the two cutoffs in the square

Put Y=X^.24999. For primes l<z forbid the **reduced** residues of s making (N-s)L(s)=0 mod l. For z<=l<=Y forbid only reduced roots of L(s). Ignoring unreduced roots enlarges the sifted family, as required. Every counted target passes since ell>Y eventually. Let g'(l) be the forbidden fraction among reduced residues. Below z the original label density g(l) is the number of nonzero distinct elements of {N,(1-m)N} mod l divided by l-1 for l different from m, and 2/m at m.

For l different from m, g'=g below z. When l divides N the reduced root set is empty. If l does not divide N but divides m-1 the two roots coincide for s=q and the label root vanishes from the reduced system for s=r. Both give one bad residue. Otherwise there are two distinct roots. At m only N-s has a root and g'(m)=1/(m-1). Thus

    V'(<z) = product_{l<z}(1-g'(l)) = m/(m-1) V_N(z).

In particular the fixed m factor exactly cancels the interval-length correction in (3). Above z, g'(l)=1/(l-1) except at primes dividing N(m-1), of which O_m(1) exceed z. All local fractions are below 1 by admissibility.

Use the orthogonal square of the cited §3 with these hits and divisors d<=Y supported on primes <=Y. Write

    D_Y = sum_{d<=Y, squarefree} product_{l|d} g'(l)/(1-g'(l)).

The model mean square is 1/D_Y, and the square is one on survivors. The coefficient bound 3^omega(d) after squaring and at most 2^omega(d) residue choices permit (4) at theta=.49998. Thus the count is at most T_J/D_Y+o(B).

We need a **lower** bound for V'(<z) D_Y. Let independent Bernoulli hits have probabilities g'(l) for l<=Y and let Z be the sum of their log l divided by log z. Expanding probabilities and using Mertens gives, with rho=log Y/log z,

    V'(<z) D_Y = Pr(Z<=rho) / product_{z<=l<=Y}(1-g'(l))
                = (rho+o(1)) Pr(Z<=rho).

Here is an elementary lower estimate for this probability. Compare to two independent layers of hits, each of probability 1/l. The first goes through Y and the second stops below z. Below z their union has probability 2/l-1/l^2. Since g'(l)<=2/(l-1), positive differences from the union are O(1/l^2), also with the finite exceptional primes absorbed. Above z the comparison with one layer has the same bound. Couple independently at each prime by a common uniform threshold for the union and the actual hit, sampling the two layer bits conditionally on the union. Their marginal joint law remains the independent product. Writing U,V for the two normalized log sums, this gives Z<=U+V+E with E nonnegative and expectation O(1/log z), uniformly in N.

For 0<=u<=rho the first layer satisfies

    Pr(U<=u) = product_{l<=Y}(1-1/l) sum_{n<=z^u} mu(n)^2/phi(n)
             = exp(-gamma) u/rho + o(1)

uniformly. The sum is log(z^u)+O(1): convolve 1/n with the multiplicative sequence having local nonconstant coefficients 1/[l(l-1)] at l and its negative at l^2 only. Its total sum is one with absolutely convergent logarithmic moment. Also E[V]=1+o(1) by Mertens partial summation. For fixed epsilon>0 first allow E<=epsilon by Markov and use independence of U,V. Then

    V'(<z) D_Y >= exp(-gamma) E[(rho-epsilon-V)_+] - o(1)
                >= exp(-gamma) (rho-epsilon-1) - o(1).

Let epsilon decrease to zero. Because rho tends to 18*.24999 and exp(gamma)<1.782, (3) and the local cancellation give (2). In particular no independence assumption on actual factors is involved.

### 4. Integrating the score and retaining selected bins

The maximal positive contribution of both orientations of (2,5), in units of B, is at most 2 C I + o(1), where

    I = integral_h^.5 w(t) dt/[t(1-t)]
      = ((1-h) log((1-h)/(1-x))-h log(x/h))/x + c log((1-x)/x).

The verifier gives 2 C I < .30278. This is still larger than G. It cannot simply be subtracted to claim that A is nonempty.

Fix x<=a<b<=.5, 0<=d<=.14, and select j=1 or 2 orientations. Retain A and the selected (2,5) rows with a<t<=b and e<=d. On the discarded (2,5) rows, the envelope for S_+ in each selected orientation can be reduced by d/x throughout this interval. Indeed w=c there and d/x<=c. Even if a particular discarded class is empty, the revised envelope is nonnegative and can be summed over the whole switched family. With J=log((1-a)/a)-log((1-b)/b), this gives the normalized retained-count liminf

    >= [ G - C (2 I - j (d/x) J) ] / tau.                         (5)

All constants use the combined nonnegative integral before replacing the switched multiplier by its upper bound. The five lower bounds before rounding down are respectively greater than .001538, .001478, .001598, .001538 and .004182. This proves the table.

### 5. Inverse estimate and joint small factors

Suppose |A|<.001 B. Then the positive (2,5) scores must supply at least (G-.001 tau-o(1)) B. One orientation alone supplies at most (C I+o(1)) B. Dividing the remainder by c+o(1) forces over .290 B positive rows in each orientation.

For a sharper total use l=.32 and b_0=(l-h)/x=4/19. Charge b_0 per positive row and only the excess by (2). The excess integral is

    I_0 = ((1-l) log((1-l)/(1-x))-l log(x/l))/x + (c-b_0) log((1-x)/x).

Thus the required total divided by B is at least

    (G-.001 tau-2 C I_0)/b_0 - o(1) > .756.

In this calculation we may count only positive rows with t>.24. All other (2,5) rows contribute at most o(B) in total positive score because w vanishes through .24. On the retained rows both primes of the semiprime side exceed X^.24. More precisely the last displayed constant before the o(1) exceeds .75685, and the upper enclosure for the total in (1) is below 1.00470. Since 1.00470-.75685=.24785, fewer than .248 B rows have a prime <=X^.24 on each side. This proves the dichotomy. It is a statement about distinct labels, not a bound for an incidence sum with multiplicities.

## First unsupported estimate / gaps

A sufficient next estimate is a lower bound of .248 B for the joint small-factor event, uniformly in N. A lower bound for its pair count alone does not suffice without controlling multiplicity. No such lower bound is assumed here.

Alternatively, if (4) held through theta=.562 for the two switched intervals and every fixed exponent bin in [.23,.5], the same proof with Y=X^.28099 would give

    [G-2*1.782 I/(18*.28099-1)] / tau > .0002.

This would force |A|>=.0002 B. The bilinear large-sieve proof above does not reach that level. Both routes still leave (3,4). Neither gives six factors alone, Lemma Ω, a prime pair, or an effective starting X.

## Quantitative gain (or quantified obstruction)

The previous simultaneous exclusion still permitted a semiprime with its smaller exponent near .25. The new alternative permits a prescribed orientation above .44, or either orientation above .47, or either orientation in the adjacent bin. It uses a different cutoff and does not inherit the previous three exclusions. The inverse bound quantifies how prevalent (2,5) would need to be for the preferred population to be sparse.

Run the linked script in research/scripts alongside its imported source. Integer and rational assertions verify the score, integrals, orientation and conditional constants. The independent local check covered 16,240 residue cases. At X=N with the same finite sample as the source (m=3,7, N=11000002+40000j for 0<=j<=324 plus 200000002, 200000008 and 200000014, excluding inadmissible inputs), 24,934 eligible rows contained 526 of type (2,5), 195 with positive score in that type, 35 in its first restricted bin, 23,670 in A, and 11,006 with a factor <=X^.24 on each side. The exact finite score check includes the log of the actual five-factor product. No counterexample to the tested identities appeared. These counts do not test a uniform asymptotic threshold. No Lean executable was available.

## Next action

Bound the joint event via a minorant supported on two nonempty sets of small prime divisors, using the full divisor multiplicities in the error estimate. For the alternative distribution route, test the actual reduced residue families of §3 rather than assuming a level gain for arbitrary residue classes.
