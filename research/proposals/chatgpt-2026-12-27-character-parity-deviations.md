# Wall II / a stretched-exponential exceptional set by keeping the real character

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `4126c5f8d4631710b02ba79b64257a64d602dc69`. Certificate `a63b40a45600e38851e20a96ba79e61e9e3a1296`.
- **Task ID:** issue #1 / Wall II / exceptional heights and simultaneous degree deficits
- **Status:** proposed unconditional partial theorem using a recent preprint. Independent review pending. No explicit starting height. The pointwise problem is open.
- **Assumptions:** J. Teräväinen, [arXiv:2610.03707v2, definitions on p. 1 and Theorem 1.1](https://arxiv.org/pdf/2610.03707#page=2), k=3, ε=1/8, including the uniqueness of the exceptional pair stated there. Mertens' formulas as in [Garcia–Lee §1](https://arxiv.org/pdf/2007.10313#page=1). Hasse's bound, [Sutherland, Lecture 7, Theorem 7.3](https://math.mit.edu/classes/18.783/2025/LectureNotes7.pdf). For quantitative conductor growth, [Montgomery–Vaughan, Corollary 11.15](https://doi.org/10.1017/CBO9780511618314.013). Elementary CRT, Fourier and character arguments below. No zero-free conjecture.
- **Dependencies:** [Heightwise degree law §§1–6](chatgpt-2026-12-27-heightwise-degree-law.md), [signed integrals §4](chatgpt-2026-12-27-signed-split-average.md), [new verifier](../scripts/chatgpt_character_parity.py) importing [the integral certificate](../scripts/chatgpt_signed_split_average.py). No DHR or switched estimate required.

## Statement

Fix an odd prime m. Let h=log X, H=floor(X/h^3), z=(2X)^(1/18). Take even X<=N<2X with m not dividing N and with 3 dividing N if m=2 mod 3. Count primes H/2<ell<=H congruent to N modulo m with

    q=(N-ell)/m,   r=N-q,   ell*q*r squarefree,   qr free of prime factors <z.

Write E_{k,l} for the count with Omega(q)=k, Omega(r)=l and L_s for the sum through k+l<=s. Use B_N=((li(H)-li(H/2))/phi(m)) times the product of 1-g_N(p) for p<z. Here g_N(m)=2/m, and elsewhere g_N(p) is the number of distinct nonzero classes among N and (1-m)N modulo p divided by p-1.

There exists η>0 such that, for sufficiently large X, outside a set of

    O_m(X exp(-(log X)^η))                                         (1)

admissible heights, all of the following hold:

    sum_{1<=k,l<=2} E_{k,l} > .03911 B_N,
    L_4 > .11082 B_N,    L_5 > .29342 B_N,    L_6 > .55036 B_N,    (2)
    sum_{(3,4) or (4,3)} Z <= o(1) B_N.                            (3)

Z is the signed excess R-b in the source. In particular the last bound is eventually below .02618 B_N. The constants in (2) allow simultaneous worst-case real-character bias. This is a trade of population size for a smaller exceptional set compared with the previous .65777 bound.

**Additional localization for prime triples.** On the same complement,

    E_{1,1} > .00391 B_N                                           (4)

unless the active exceptional conductor Q defined below exists and

    Q divides K_m N,     K_m = 840 rad(m(m-1)).                     (5)

If some p>=7 divides Q but does not divide N, then even within (5),

    E_{1,1}+E_{1,2} > .00488 B_N.                                  (6)

Thus failure of (6) on this complement requires Q dividing 120 N. Condition (5) is an additional possible exception for (4) only. It is not absorbed into (1). For every fixed A, the active Q is eventually larger than h^A by the real-zero bound cited above. This yields O_m(X K_m/Q+1) possible heights in (5), without an asserted stretched-exponential bound for their number.

## Proof or derivation

### 1. Two sieve cutoffs and the biased formula

Let c>0 be the exponent in the cited U^3 theorem and take

    δ=min(c/20,1/300),    u=h^δ,    w=exp(u),    w'=exp(h^.08).

At level w call the exceptional pair (χ,β) active if it exists and λ=(1-β)h<=u^2. Write Q for its conductor and b=exp(-λ). In the inactive case take b=0, Q=1 and omit all character terms. On the active branch Q<=w, and the same pair is exceptional at w' since u^2/h=o(1/log w'). Uniqueness at the larger level identifies the character. As β tends to 1, Q tends to infinity. Indeed Corollary 11.15 gives 1-β >>_ε Q^(-ε) for each fixed ε, proving also the assertion after (6).

Define a probability average over residues a modulo Q conditioned on a(N-a)(N-ma) being coprime to Q. The set is nonempty by admissibility. Use the point mass with character terms omitted for Q=1. In the active case write x=χ(a), y=χ(N-a), t=χ(N-ma) and set

    F_{k,l}=E[(1+(-1)^k b x)(1+(-1)^l b y)(1-b t)].               (7)

The averages in (7) belong to [0,8]. With D_k the source's ordered simplex mass (t_i>=1/18, sum one, density dt_1 ... dt_{k-1}/product t_i, D_1=1), we claim

    E_{k,l}/B_N = C D_k D_l F_{k,l} + o(1),    C=(exp(gamma)/18)^2. (8)

As in the source this is simultaneous for the fixed degrees 1 through 17 and any fixed finite collection of boxes in their first k-1 and l-1 increasingly ordered log coordinates, using the corresponding restricted masses. All errors here tend uniformly to zero off (1), with the exceptional constant also allowed to depend on the fixed collection. It is essential that the distortion in (7) depends on parity alone, not the positions of the factors.

### 2. Replacement at stretched-exponential precision

We spell out the changes to §§1–4 of the source. Let C_w be the indicator of integers prime to every prime <=w multiplied by rho=product_{p<=w}(1-1/p)^(-1). For X^(1/20)<=Y<=4X, Theorem 1.1 gives normalized U^3 error O(exp(-u/32)+exp(-(log Y)^c)) for Lambda on (Y,2Y] compared with its Siegel model. At inactive levels the discarded correction is at most rho exp(-u^2/20). Thus use

    C_w(s)(1-χ(s)s^(β-1))/log s

for the prime indicator, omitting the correction if inactive. The three Cauchy steps of the source cost only powers of h. More precisely, for a test |f(N)|<=1 the other arguments are three nonparallel forms, all nonparallel to s. Translating in each kernel and applying Cauchy produces the U^3 cube of the distinguished error. For ell use (ell,q) and the other forms q,(m-1)q+ell,mq+ell. For a product side v=P s with P the product of the first k-1 ordered primes split N=a+P y. The other arguments after affine rescaling are y,y-s,y-ms for v=q, or y,y-s,(1-m)y+ms for v=r. Each residue costs O_m((X/P)^2 exp(-u/50)) including interval and log weights, dyadic subdivision and prime powers. Summing over a and P costs only X^2 times the saving since sum 1/P is bounded. The ell sum obeys the same estimate at scale X. The cross-square exclusions cost O_m(X+H) in total as before.

For clarity, the subsequent Fourier removal must retain the character. For k>=2 let I=[X/(2m),2X], P run over products as in the source, and in sums at v impose v in I and v/P>p_max(P). For coefficients A(P) define

    a_A(v)=sum_{P|v} A(P) C_w(v/P)/log(v/P),
    U_A(v)=sum_P A(P)/(P log(v/P)).

The second sum has no divisibility condition. We need A=1 and A(P)=χ(P)P^(1-β), both bounded by exp(2u^2) on the support. Since primes of P exceed Q, multiplicativity and reality give χ(v/P)=χ(v)χ(P) when P|v. The side after prime replacement is therefore

    a_1(v) - χ(v)v^(β-1) a_A(v).

We replace both a terms by C_w U terms. For either coefficient choice the Fourier supremum of a_A-C_w U_A is at most X exp(-u^4) for large X, as follows.

* Truncate inclusion-exclusion at floor(u^5) factors. The L1 error on [1,T] for C_w is bounded by rho T (sum_{p<=w}1/p)^(j+1)/(j+1)! at order j. Hence both errors, even with the coefficient cost, are o(X exp(-2u^4)). The divisors d are <=exp(u^6).
* Use denominator cutoff D=ceil(exp(u^8)). For |alpha-a/j|<=2D/X, j<=D, (a,j)=1, both sums have the same main integral for each P,d. Indeed P is a unit modulo j and along the d-multiples the phase mean is 1_{j|d} in either sum. The substitution v=Ps gives the same density 1/(dP log(v/P)). Partial summation gives error O_m(j(1+D)|A(P)|) per pair. As P<=2X/z, the total is X^(1-1/18+o(1)).
* Off these arcs the source's bilinear bound applies to the untruncated first sum. In dyadic blocks P of size M and s of size T with MT comparable to X, its square is bounded up to an m-dependent constant by

      exp(4u^2) h^2 MT [ T + (1+M/j)(T+j log(2j)) ],

  for a Dirichlet approximant D<j<=X/D of error <=1/j^2. Cauchy in s leaves an interval for each pair P,P' and the phase spacing in blocks of length floor(j/2) is at least 1/(2j). Both M,T are >>_m X^(1/18). For the second sum use ||d alpha||>2D/X and the O_m(exp(2u^2)/h) total variation of U_A. This proves the stated supremum.

Multiplication by χ(v)v^(β-1) on I costs O_m(Q h) in Fourier L1 by periodic expansion and partial summation. Expand C_w(ell) only to floor(u^2) factors, with negligible L1 error O(X exp(-u^2)) in that variable. Including the periodic character and interval weights, the expansion costs at most exp(O(u^3)) in Fourier L1. Each phase in ell separates in q,r. Parseval bounds the remaining pairing with f(q+r) and the opposite side by the Fourier supremum times O_m(X h^2), since the replaced side models are bounded by O_m(h) (in the correction, (v/P)^(β-1)<=1). These losses fit inside the exp(-u^4) saving.

Write M_N for the sum over q in the ell window of the three resulting models. For a degree-one side use the prime model directly. Taking f to be the sign of the discrepancy gives

    sum_N |E_{k,l}-M_N| <<_m X^2 exp(-u/60).                        (9)

As B_N >>_m X/h^6, outside O_m(X exp(-u/100)) heights the discrepancy is at most B_N/h, sufficient for (1) with η=δ/2.

### 3. Computing the sign of each cofactor

For an active pair we need the signed reciprocal measures

    sum_{p in [z,2X]} χ(p) p^(1-β) / p  times the point mass at log p/h.

They converge on fixed subintervals to -dt/t. Since the raw weights may grow, we give the precision argument instead of asserting bounded total variation for this measure.

On each dyadic interval (Y,2Y] intersecting [z,2X] apply Theorem 1.1 at w'. The uniformity error for Lambda is O(exp(-h^(10δ))) for large X. Against χ(s) times an arbitrary subinterval, Fourier expansion costs O(Q h) since U^3 dominates each normalized Fourier coefficient on the ambient prime cyclic group of the source. Partial summation for s^(1-β)/(s log s) costs O(exp(2u^2)/Y), and prime powers are negligible. In the model the weighted numerator simplifies to

    C_{w'}(s) (χ(s)s^(1-β) - χ(s)^2).

The first term has zero periodic mean before the smooth power weight, the second has mean one before its minus sign. To justify the means on this interval truncate C_{w'} at floor(h^.2) factors. All divisors are <=exp(h^.28). For each d the mean of χ(s)1_{d|s} over lcm(d,Q) is zero, by orthogonality if d is a unit and vanishing otherwise. For the squared term C_{w'} χ^2=C_{w'} exactly. Its density is one after normalization. The sieve tail is O(Y exp(-h^.19)) by the same factorial bound, both for integer sums and for periodic means. The aggregate rounding cost before smooth weights is <=exp(O(h^.28)) by summing errors O(Q) per divisor. Hence the signed reciprocal sum on **any** subinterval differs from the negative integral of ds/(s log s) by O(exp(-u^5)), even after summing the dyadic pieces.

To pass to products split the log coordinates into cells of width at most exp(-u^3), with O(exp(u^3)) cells per coordinate. For fixed k the accumulated rectangular errors are o(1). The raw absolute mass in one coordinate is O(exp(2u^2)) by Mertens, and on an interval of width Δ it is O(exp(2u^2)(h Δ+1/z)) by summing even over integers. A boundary strip at any ordering, box or last-factor hyperplane therefore costs o(1) by fixing all other coordinates. Use the **actual** boundary log(v)/h in this estimate. The factor h/log(v/P) has bounded derivatives on the retained region, so freezing it on cells gives o(1) error. Only after integrating against the limiting density do we move log(v)/h to 1, at cost o(1). This proves uniformly on I

    h U_A(v) = (-1)^(k-1) D_k(box) + o(1),
    h U_1(v) = D_k(box) + o(1).

The latter is also the source's ordinary Mertens calculation. On I, v^(β-1)=b+o(1), and the same holds on the ell window since u^2 log h/h tends to zero. This explains the parity in (7).

At fixed N average the three C_w factors with the character weights, first holding the residue of q modulo Q fixed. For p dividing Q the units condition is already imposed. For other p<=w remove the roots of q(N-q)(N-mq) by CRT, using Bonferroni through floor(u^2) factors. The total rounding error before normalization is at most Q(3w)^(floor(u^2)+2)=X^o(1) and the factorial tail is smaller than every inverse power of h. Thus the character factor is exactly the conditional mean (7) in the main term. The density without it is product_{p<=w}(1-nu_p/p) with nu_p the number of roots. As in §5 of the source, 1-nu_p/p=(1-1/p)(1-g_N(p)) except at m where the first factor is absent. Mertens and the tail comparison O_m(h/w) in the logarithm give C B_N after multiplying by rho^3 H/(2m h^3). Errors from replacing the smooth terms are o(B_N) by this same positive unweighted estimate. Together with (9) this proves (8).

### 4. Parity minima and the signed split

In the active case the largest odd prime p dividing Q tends to infinity. Indeed a primitive real character has squarefree odd part and 2-part dividing 8: the odd-prime reduction kernels are of odd order and every 1 mod 8 unit is a square modulo powers of two. At p the character is the Legendre symbol. The conditional distribution factors by CRT. For large p outside m(m-1), if p divides N all three forms are nonzero multiples of a and the first and third moments (each single sign and the product of all three) vanish locally. Otherwise there are three distinct excluded roots. Each single sum over survivors has modulus at most two. The triple sum is bounded by 2 sqrt(p) by Hasse on the nonsingular cubic

    y^2 = a(N-a)(N-ma),

with one point at infinity. Thus the global expectations of x,y,t and xyt are o(1) uniformly. In particular E(1-b t)=1+o(1).

For each fixed x,y the four numbers (1+(-1)^i b x)(1+(-1)^j b y)/4, i,j in {0,1}, are probability weights. Multiply by the nonnegative ell factor and average. The resulting weights sum to 1+o(1), also in the inactive case. Thus any nonnegative combination of degree counts admits a lower bound by the **minimum** of the four corresponding parity sums with coefficient 4C. The verifier obtains the following strict lower bounds from the D_k recursion of the source:

| degrees | even/even | mixed, each order | odd/odd |
|---|---:|---:|---:|
| k,l<=2 | .31397 | .11082 | .03911 |
| k+l<=4 | .31397 | .11082 | .29342 |
| k+l<=5 | .31397 | .55036 | .29342 |
| k+l<=6 | .76328 | .55036 | .76709 |

This proves (2). In the first line the mixed and even/even cells use D_2 and D_2 squared respectively. For (3), apply (8) to the finite upper and lower cells of the signed integral certificate. Equivalently, approximate that bounded piecewise continuous score to any fixed accuracy, using the fact that its mark boundaries are null and its finite-size correction is O_m(1/h). The same factor F_{k,l} multiplies every cell of a given orientation, including negative terms. By symmetry each orientation has half the unperturbed signed integral, whose sum is strictly below -.00721. Therefore

    sum Z / B_N <= -.00721 (F_{3,4}+F_{4,3})/2 + o(1)
                 = -.00721 (1-b^2 E[xy]) + o(1) <= o(1).

For a literal single exceptional set one may use the fixed finite certificate cells: the interior and outer bounds in that certificate already imply the displayed strict coefficient, with an o(1) perturbation in each cell. The last equality uses cancellation of the mixed terms and the vanishing odd moments. This is why no lower bound on the mass of J_N is needed.

### 5. Localizing the remaining obstruction to primes

For the active case write R_xy=E[xy], and likewise for the other pairs. Then

    F_{1,1} = 1 + b^2 (R_xy+R_xt+R_yt) + o(1).

If (5) fails there is p>=11 dividing Q outside Nm(m-1). At such p each local pair sum on the p-3 survivors has modulus at most 2. Indeed the complete sum for two nonproportional affine forms with nonzero slopes equals minus the symbol of their slope product, by the bijection given by their quotient off the denominator root. One more point was deleted. For p>=13 the sum of the three absolute normalized moments is therefore <=6/(p-3)<=3/5. At p=11 the maximum is 1/2 by checking m=2,...,10 after scaling a by N. Other CRT factors have modulus at most one. Hence F_{1,1}>=2/5-o(1), proving (4).

For (6), retaining the whole k=1 row through l=2 and using D_2>1 gives a lower bound after normalization by B_N of

    2C E[(1-b x)(1-b t)] + o(1) = 2C (1+b^2 R_xt) + o(1).

For p>=7 dividing Q outside N, the local x,t correlation has modulus <=2/(p-3)<=1/2 when m is neither 0 nor 1 modulo p. At m=0 the ell sign is constant and deleting a=N leaves absolute correlation 1/(p-2). At m=1 the ell and r roots coincide, so the complete pair sum gives the same bound 1/(p-2). This proves (6) with slack. Inactive levels have all F equal to one.

**Test against deleting the small-prime caveat.** Take Q=77, χ the product of the Legendre symbols at 7 and 11, m=13 and N=22 modulo 77. These residues also occur at arbitrarily large admissible even N. Exactly 40 classes survive and none has x=y=t=-1. Thus the local prime factor (7) at the limiting test b=1 vanishes even though 7 divides Q and does not divide N. Equivalently the pair sums at 7 are (1/2,-1/2,0) and at 11 they are (-1,1,-1), with vanishing odd moments at 11. This is an obstruction to a purely local inference, not a claim of a zero for this character or a counterexample to Goldbach.

## First unsupported estimate / gaps

The exceptional set (1) can still contain a single failure of (2) or (3). The argument uses an arbitrary sign in (9), but the total error there is much larger than a single B_N. Also the real-character distortion on (5) cannot simply be replaced by one. The additional prime constraint is stronger than ordinary Goldbach. No exceptional-set assertion here proves the binary conjecture or Lemma Ω.

## Quantitative gain (or quantified obstruction)

The previous exceptional estimate allowed every fixed inverse power of log X. Equation (1) improves the scale for the signed upper gate and the populations in (2), at the cost of keeping the explicit distortion (7). In particular a simultaneous loss of every parity block cannot explain a six-factor failure in the local model.

Run `python3 research/scripts/chatgpt_character_parity.py` alongside the source integral verifier. It checks the grid minima, 12104 nonempty local distributions through p=251 for N=0 or 1 after scaling, the special p=11 bound, and the conductor-77 example. These checks do not verify the analytic transfer. Lean and Lake were unavailable locally.

## Next action

Separate the three U^3 replacement errors in (9) from the bilinear errors. The latter give a larger stretched-exponential saving before the ell expansion. A new sparse-height argument would have to control the former on a much smaller support than (1), with the character factor kept throughout.
