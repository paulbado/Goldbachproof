# Mur II. Arbitrary scattered exceptions in short windows by two sampling bounds

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic concentration, high moduli
- **Status:** proposed proof for independent review. Uniform over the window and subset, asymptotic only. No pointwise exclusion.
- **Assumptions:** PNT and partial summation, elementary divisor estimates, Poisson and Parseval, the squarefree Weil bound for Kloosterman sums (Iwaniec–Kowalski, Analytic Number Theory, Cor. 11.12 as used in the [H++ audit](../audits/claude-2026-12-16-hpp-referee.md)). The second derivative integral estimate used in H++ also follows by splitting at derivative size equal to the square root of the curvature and integrating by parts.
- **Dependencies:** [H++ §§1–4,9](../../docs/hooley-large-residue.md) at the base commit for the small denominator and outer strips, [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) only for the switched endpoint bound, [#91 supplement §3](https://github.com/paulbado/Goldbachproof/blob/3f600eca3aea4c746d4bb395d8f126aacbd8b06a/research/proposals/chatgpt-2026-12-23-parseval-gap.md) for the low cutoff. No factorable linear sieve, AP2, AP3 or assumption of random heights.

## Statement

Write X=P^(5/3), L=log P with P a sufficiently large prime. Set

    V(N) = #{odd prime l<=P : N-l has a prime divisor >P}.

Take ANY set E of M>=P^m distinct indices j in [0,T] with N_j=2(n+Dj) in [X,2X], n,D integers, D positive, T<=P^beta, DT<=P. We can shift the first selected index to 0. For each row below the proposed uniform conclusion is

    mean_(j in E) V(N_j) >= .004 P/L.                                 (1)

| m | beta | a | v | u | z |
|---|---|---|---|---|---|
| .710 | 1 | .8549 | .9488 | .239 | .521 |
| .660 | .920 | .8299 | .971 | .2315 | .496 |
| .600 | .820 | .7999 | 1 | .221 | .466 |

In particular **every interval of length 2P** in the critical block contains fewer than P^.710 even N with V(N)<=.0039 P/L. Every interval of length 2 P^.820 contains fewer than P^.600 such N. Take D=1 and choose the exceptions themselves. The smaller exponents also apply to the specified progressions with holes. Neither the starting residue nor the subset has to be chosen in advance. The global exponent does not follow by adding these local counts.

## Proof or derivation

### 1. First powers through P^a

We bound the mean over E of the sum over labels l of log q for each prime q<=P dividing N_j-l, initially counted once. On a clipped prime dyad Q<q<=2Q the discrepancy from the model (#labels) sum log(q)/q is

    sum_(q,1<=r<q) (log q/q) A(r/q) B(r/q),

where A is the unnormalized sum of e(-l x) over labels and B the mean of e(N_j x), e(x)=exp(2 pi i x). The sum of |B|² at those fractions is O(Q²/M+QL) by adding r=0 and counting prime divisors of each nonzero difference. The sum of |A|² is O((P+Q²)P) by spacing.

Here and below the sampling bound for a polynomial of degree J>=1 with frequencies in [-J,J] is O(R J) times its integrated squared modulus, if each arc of length 1/J contains at most R samples including multiplicities. Average over arcs around the points, adding the integral of twice the absolute product of polynomial and derivative, then use Cauchy and Parseval. For the fractions above the spacing is at least 1/(4Q²).

Cauchy now gives O(L sqrt((P+Q²)P(1/M+L/Q))) per dyad. The sum from L^10 through P^a is o(P) since 2a<1+m. Below L^10 the elementary progression bound O(P/(phi(q)L)) for reduced classes suffices. For any prime power r=q^j<=sqrt P this bound follows by sieving the progression indices of length Y=P/r at Y^.2, omitting q, with O(1) errors per lcm by CRT. The square described below has denominator at least (1-1/q)log(Y^.2) by separating the q part in the harmonic sum. Nonreduced classes allow only l=q. This proves an upper cost (a+o(1))P by PNT.

### 2. Sieve and primitive denominator

Use clipped prime dyads in P^a<q<=P^v with Q=P^t, staying below P^(1-tau) for now with tau small and fixed. Majorize labels by a fixed nonnegative smooth compactly supported W(l/P), W>=1 on [0,1], integral as close to one as desired. On odd labels use a Selberg square on odd squarefree indices up to P^(z/2). The cost of omitted prime labels below this cutoff is O(P^(z/2)L) since each actual row costs O(L). For sieve coefficients c_i, c_1=1, the main quadratic form is

    sum_(i,j) c_i c_j/[i,j] = sum_b phi(b) (sum_(b|i) c_i/i)².

Choose the inner sum mu(b)/(phi(b)G), where G is the sum of 1/phi(b) on the support. Inversion gives c_1=1 and |c_i|<=i/phi(i). Grouping the odd harmonic sum by radicals gives G>=(z/4)L-O(1). Hence the coefficients alpha_d after grouping lcm d<=P^z are P^o(1), supported on odd squarefree d. These d are smaller than q.

For the label sum on odd multiples of d congruent to N_j modulo q, Poisson gives exactly

    P/(2dq) sum_h (-1)^h W_hat(hP/(2dq)) e(h(n+Dj) inv_q(d)/q),

with negative sign in the Fourier transform and inv_q denoting inversion modulo q. The h=0 term gives cost at most (2/z+o(1)) times P log(2)/L after shrinking the smooth enlargement. It remains to save a fixed power against P for the nonzero terms with the log q weights and alpha_d.

**Reduce before sampling.** Write d=g b and h=g k with g=gcd(d,h). Then (k,b)=1 and (-1)^h=(-1)^k. The same sum results with d,h replaced by b,k and the coefficient

    gamma_b = sum_(g b<=P^z) alpha_(g b)/g = P^o(1) in absolute upper bound.

There is no dependence on k, q or j in this coefficient. In particular do not pay a new multiplicity for each divisor of an unreduced numerator. Split b into dyads U<=b<2U clipped at P^u, and put H=U Q/P. Truncate at 1<=|k|<=C H P^xi for arbitrarily small fixed xi>0. Rapid decay makes the total discarded error smaller than every fixed negative power. Empty blocks need no estimate.

### 3. Small b, including the primitive restriction

For b<=P^u work at each height separately. We recall the H++ argument to specify why it still works for the reduced coefficients. By Cauchy in q extend the second moment to all integers q with a smooth dyadic majorant, retaining (q,b)=1 inside. The outer square-root factor is O(sqrt(Q)L) and the normalization O(1/H) is outside. After expansion, restrictions (k,b)=1 are independent of q. The remaining smooth amplitudes as functions of q/Q have uniformly bounded derivatives by Schwartz decay.

Put B=[b1,b2], w=k1 B/b1-k2 B/b2. The diagonal w=0 requires equal reduced fractions and costs O(Q U H P^(xi+o(1))) inside the second moment. Otherwise reciprocity gives the two phases with sum

    -(n+Dj) w inv_B(q)/B + (n+Dj) w/(Bq).

The size V0=|(n+Dj)w|/(BQ) lies between a constant times X/(U²Q) and O(X P^xi/P). The lower bound is a positive power since 2u+v<5/3. Completing q modulo B gives Q/B times a sum of Kloosterman sums times integrals, with dual index r and phase in x=q/Q equal to ±V0/x-rQx/B. Index zero is negligible by parts, as are |r|>C B V0/Q for sufficiently large C. The tails are summable by repeated parts with decay in V0+|r|Q/B. The remaining integrals cost O(1/sqrt(V0)) by curvature. Weil gives P^o(1) sqrt(B gcd(r,B)) independently of the first argument, and the sum of sqrt(gcd(r,B)) over positive r<=R is at most R times the divisor count of B. This gives O(P^o(1) sqrt(B V0)) per pair.

Thus the whole block costs at most

    P^(O(xi)+o(1)) [sqrt(PQ) + U^(3/2) sqrt(Q) P^(1/6)].

Here X=P^(5/3). Both terms save a power by t<=1-tau and 6u<5-5/3-2v. The same argument with the usual smaller level applies on the outer strip in §5.

### 4. Larger b, two samplings on the same block

For U>=P^u we show that the **square** of the entire block is at most

    P^(O(xi)+o(1)) (T+U²)/M (P Q/U + X).                              (2)

Take T>=1. Write q=c modulo b, (c,b)=1. Reciprocity now leaves for each k the factor

    e(-n k inv_b(c)/b) e(k n/(bq)) F(-D k inv_b(c)/b + D k/(bq)),
    F(y)=mean_(j in E) e(j y).

Keep the middle oscillation intact. Put y=Q/q in [1/2,1]. Apart from that oscillation the coefficient, after removing 1/H, is a bounded scalar depending on b,k,c times

    y W_hat(k P y/(2 b Q)) F(-D k inv_b(c)/b + D k y/(bQ)).            (3)

The scalar includes gamma_b, bounded by P^o(1). For partial summation write each coefficient as its value at 1/2 plus the integral of its derivative up to y. The indicator restricting q in the integral just selects a subinterval. Cauchy in the integration variable therefore bounds the second moment by a constant times those for the initial vector and the vectors of derivatives integrated over y.

For fixed b,c sample the k-polynomial at n/(bq) modulo one as q varies in that class. In the real lift the range has length O(X/(UQ)), and adjacent values are separated by at least a constant times X/Q², since q changes by at least b. Thus any arc of length 1/J, J comparable to H P^xi and at least 1, has multiplicity

    O((1+X/(UQ))(1+Q²/(X J))).

Here X/(UQ) is large since z+v<5/3. By sampling, the squared norm costs at most

    O((X/(UQ))(J+Q²/X))                                               (4)

times the sum of squared coefficients for that b,c. The same estimate covers every subinterval. This step could fail if one omitted the number of wraps of the lifted interval.

Now bound those coefficient squares **together** over b,c,k. For fixed k let g=gcd(D,b). Since (k,b)=1 the centers -D k inv_b(c)/b are reduced fractions of denominator b/g, with at most g lifts per numerator. For fixed g|D the denominator determines b. These distinct centers have spacing at least a constant times (g/U)². The translation D k y/(b Q) varies with b but has magnitude O(P^xi/T) since DT<=P. Hence every arc of length 1/T after translation sees at most

    O(g (1+(U/g)² P^xi/T))

samples. Apply sampling to F and to F'/T, both with squared integral O(1/M). Differentiating (3) costs at most P^O(xi) by the same translation bound and smoothness. For fixed g there are at most O(H P^xi) k. The resulting bound contains g T, not T. To remove this factor when D is not one, apply Cauchy in (q,b) **separately for each g**. There are only O(U/g) such b. In detail the coefficient square sum at fixed g is at most

    P^(O(xi)+o(1)) H g (T+(U/g)²)/M.

The first Cauchy factor squared costs O(Q U L²/g). Multiplying by (4) and the normalization H^(-2) proves (2) at fixed g, using Q²/H=PQ/U. Summing over g|D loses only P^o(1). In particular (2) requires neither an interval structure on E nor any pseudorandomness. Counting each reduced numerator only once without the compensating Cauchy factor would be wrong, e.g. b=D=5 and k=1 give four copies of the center zero.

For U=P^w, u<=w<=z, the four exponents on the right of (2) before losses are bounded by

    1+v+beta-m-u,    1+v+z-m,    5/3+beta-m,    5/3+2z-m.

All are strictly below two. Take xi sufficiently small after tau. Logarithmically many blocks preserve a power saving. This gives the asserted profile 2/z.

### 5. Integration and powers

Where v<1 use §3 with sieve level (5-5/3-2t)/6 minus arbitrarily small fixed slack on [v,1-tau]. The zero-frequency condition holds strictly there. On q>P^(1-tau) use the two-form bound of #77 §1. For the actual height exponent K=log N_j/L=5/3+O(1/L) it costs at most

    8 (1/(2-K-tau) - 1/(2-K)) + o(1)

in units of P. Indeed the switched cofactor (N_j-l)/q lies between (N_j-P)/P and N_j/P^(1-tau), and the interval for q has length at least P^(2-K-tau). Thus its polynomial length and the uniform singular-product averaging used there persist. For higher powers through sqrt P use the reduced-class estimate of §1 and convergence of the sum of log q/phi(q^j) for j>=2. Above sqrt P sum P/q^j+1 using convergence for the reciprocal tail and O(sqrt(2X)L²) for the ones. Bases dividing the height cost O(L²) in total.

Sum dyads, then shrink the smoothing and level slacks and send tau down to zero. The limiting upper log cost in units of P is

    C = a + 2(v-a)/z + 6 log(1+3(1-v)/2).

The rational upper bound using log(1+x)<=x-x²/2+x³/3 for x>=0 gives respectively 1.659372, 1.654340, 1.658699 as strict upper bounds. Each is below 83/50=(5/3)(1-.004). Every row without a prime above P contributes at least log(X-P) to the supported mass. The number of labels is asymptotic to P/L, proving (1).

## First unsupported estimate / gaps

The main audit request is the joint sampling step (3)–(4) including the moving centers, primitive reduction and split by g. When M=1 the term X U²/M in (2) already forces w<1/6 for a power saving from that term alone. The proof also uses the small physical span to keep the coefficient derivative bounded. It gives no exclusion at a prescribed height, no global bound by simple summation and no numerical P0.

## Quantitative gain (or quantified obstruction)

The .456 run-length proposal in #91 tests complete progressions. Here one may pick the worst subset after observing the heights. For example, even in a P-length interval entirely filled at the cap allowed in #91's packing statement, this argument still bounds the uncapped number of exceptions by P^.710. The .600 exponent applies at the smaller window scale. Neither conclusion asserts an improvement to the .658 count of #85 in a full prime rank.

The companion checks rational budgets, 12,000 phase reductions, 600 shifted energy tests, 7,975 occupied bins and 2,304,354 sliding windows over nine primes. In each window it selects the M smallest witness counts. The smallest normalized mean observed was about .56605 at P=29, initial height 326, step 6, ten terms and eight selected. No inference about an infinite range is made from this scan. The Lean file checks the finite parameter inequalities and the sampling algebra only.

## Next action

Bound the second moment jointly across separated windows without paying the frequency variation of a single polynomial spanning the whole block. Keep the g-dependent Cauchy split.
