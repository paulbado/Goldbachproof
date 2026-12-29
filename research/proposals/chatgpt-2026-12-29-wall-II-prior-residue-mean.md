# Mur II: exact local pair mean after conditioning on the actual previous-prime residues

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** 3d65d06733df21bcf3e89d9f352ae30fd942fb50 (PR #121, local height means)
- **Task ID:** issue #1 / Mur II / prior-rank condition / actual CRT positions and signed modular completion
- **Status:** proved unconditional asymptotic for the clipped pair statistic on height windows restricted to actual prime residues of the previous prime, including arbitrary fixed large subsets of these residues and source labels. New signed finite-field bilinear estimate; it is used only after summing height. Conditional translation to the existing Wall II bridge is separately stated. NO individual-height exclusion, NO AP2-h* proof, NO Goldbach claim.
- **Assumptions:** PNT, reciprocal-prime Mertens; two-linear-form Selberg upper bound (the proof and uniformity below use the exact elementary Selberg argument of #131); the exact height-average theorem in source 3d65d06, Part B, whose analytic input is Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), 623–675, DOI [10.4007/annals.2026.203.2.6](https://doi.org/10.4007/annals.2026.203.2.6), Cor. 1.3 (uniform short-interval PNT); finite-field additive orthogonality, Cauchy–Schwarz, elementary dyadic decomposition. Conditional transfer only: H++/AP3 and small-factor debit as explicitly used in f4a32a0 and 3d65d06; no improved uniform AP2 or new distribution hypothesis.
- **Dependencies:** [WilliamsonMurII.lean PreviousRankConditions](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean); [#131 rank quotient filter, two-linear-form upper sieve](https://github.com/paulbado/Goldbachproof/pull/131) and audit [#145](https://github.com/paulbado/Goldbachproof/pull/145); [clipped pair target f4a32a0](https://github.com/paulbado/Goldbachproof/blob/f4a32a00016478c5f37c564178c35f21c7425f0e/research/proposals/chatgpt-2026-12-29-wall-II-clipped-surplus.md); [local pair means 3d65d06](https://github.com/paulbado/Goldbachproof/blob/3d65d06733df21bcf3e89d9f352ae30fd942fb50/research/proposals/chatgpt-2026-12-29-wall-II-local-pair-means.md); [#151 Addendum 3](https://github.com/paulbado/Goldbachproof/blob/c8c61c3bcd9ecc41ad7d300838b516327bafb941/research/audits/claude-2026-12-29-audit-121-countermodels.md). This is a different signed completion in the single previous prime modulus, not a claim to beat the large sieve diagonal at general conductor.

## Statement

Let P->infinity through odd primes, p=prevprime(P), L=log P, K0=5/3, K1=12/7. Fix 0<eta<1 and a,b>=0 such that

    a+b < 2(1-eta).                                             (1)

Let X have K=log_P X in [K0,K1], and consider ANY H with

    X exp(-L^eta) <= H <= X.                                    (2)

Let J_p be the set of odd primes <=p, identified with distinct residues mod p (including p as residue 0). Independently of N, choose arbitrary subsets A,B of J_p, possibly depending on P,X,H, with

    |A| >= c_A p/L^(1+a),  |B| >= c_B p/L^(1+b)

for fixed positive c_A,c_B. Define the actual previous-rank eligible set

    E_A = { even N in (X,X+H] : N mod p lies in A mod p }.

For h=.93, w_h(t,u)=min(t,h)+min(u,h)-h and G_l(N)={distinct primes sqrt(P)<q<=P dividing N-l}, put

    M_B(N) = (1/|B|) sum_(l in B) sum_(q<r in G_l(N))
                                 w_h(log_P q,log_P r).
    J(K,h)= integral_(.5<=t<=u<=1, t+u<=K) w_h(t,u) dt du/(tu).

**Theorem (unconditional).** Uniformly in X,H,A,B as above,

    (1/|E_A|) sum_(N in E_A) M_B(N) = J(K,h)+o(1).               (3)

In particular A=B=J_p is permitted. The actual PreviousRankConditions impose precisely the residue membership in J_p, as well as N>=3p+3 (automatic on this band). The mean for the full original prime-label set l<=P differs from the one for B=J_p by o(1). This is NOT conditioning on the unknown event BadFamily or on a residue set chosen in response to individual N. It is a genuine uniform result for a class of necessary prior-rank restrictions.

For example eta=1/2, a=1/2, b=0 allows A to be any subset of prime residue labels of size at least c p/L^(3/2), while B may be all source primes. The window length can be as short as X exp(-sqrt(log P)), smaller than X/log^C P for every fixed C. The lower exponent scale K is the same as in the actual project.

**Quantitative difference lemma.** The conditional mean in (3) differs from the ordinary odd-integer divisor mean of the same pair score over (X,X+H] by at most

    O_{eta,a,b,c_A,c_B}(
       L^(a+b+2eta-2) (log L)^2
       + L^(4+(a+b)/2) exp(-2 L^eta)
       + L^(1+(a+b)/2) exp(L^eta) (P^(-1/2)+P/X)
       + p L^(1+min(a,b))/H + 1/|B| + 1/p
       ).                                                       (4)

This controls the conditioning effect itself, separately from the analytic o(1) in the unconditioned mean. In particular (1) gives a vanishing difference. The signed modulus sum in the proof is genuinely evaluated with phases intact, not via coefficient-uniform absolute hybrid moments.

**Closing-target consequence (conditional transfer only).** Set D(K)=.212+.8(K-5/3), as in 3d65d06. With B=J_p and any A satisfying (1), at least 56% of E_A have the actual full-label score at most D(K), for all sufficiently large P. This fraction assertion for the score itself is unconditional. As in 3d65d06, assuming the earlier H++ and AP3 bounds and small-factor debit, those heights in the central band cannot be BadFamily heights. Thus the prior residue restriction can be incorporated without losing the mean, rather than incorrectly extrapolating the unconditioned 7% result to a set of density about 1/L. Nothing excludes isolated bad heights in E_A.

## Proof or derivation

### 1. Exact previous-rank reindexing and Fourier filter

Work first without q=p or q=P in the pair score, using high primes sqrt(P)<q<p. For P large, N<=2X<P^2, so each N-l has at most three distinct high prime factors. In any fixed height, a prime q=p or q=P is incident to at most one source label l in B: their residues mod q are distinct. Removing these two primes changes M_B(N) by O(1/|B|) uniformly (at most two pairs incident to each excluded prime). For the ordinary n-average their removal costs O(1/p+1/H), also since there are at most three factors per integer. With p~P by PNT, this can be absorbed in (4), since 1/H<=1/p. Define F(n) as the clipped score of distinct pairs q<r in the reduced high-prime set dividing n. It is nonnegative, uniformly bounded (indeed <=3), and F(n)=0 whenever n is divisible by p: if n=p q r times any positive integer, n>pP whereas n<=2X=o(pP). This last fact is important for the zero-residue exception below.

The number of eligible even heights is

    |E_A| = |A|(H/(2p)+O(1)).

Each residue class mod p meets the even progression in one class mod 2p. Let n=N-l (odd). Define

    C(s) = #{ (j,l) in A x B : j-l=s mod p }.

The unnormalized conditional numerator is exactly sum_(n odd) F(n) times the number of l in B with X<n+l<=X+H and n+l mod p in A. Replace its height window by X<n<=X+H. Only two boundary intervals of total length O(p) are changed, each having at most C(n mod p)<=min(|A|,|B|) choices per n. The normalized error is O(p^2/(H max(|A|,|B|)))=O(p L^(1+min(a,b))/H).

Write e_p(z)=exp(2 pi i z/p), S_U(k)=sum_(u in U)e_p(ku) for U=A,B. Exactly

    C(s) = (1/p) sum_(k mod p) S_A(-k) S_B(k) e_p(ks),         (5)
    (1/p) sum_(k mod p) |S_A(-k) S_B(k)| <= sqrt(|A||B|).      (6)

Equation (6) is Parseval and Cauchy, using distinct residues of the sets; no PNT in AP mod p is assumed. The k=0 coefficient in (5) is |A||B|/p. Dividing its contribution by |B||E_A| gives (2/H)(1+O(p/H)) times the odd-integer divisor sum. No independence of prime labels or previous offsets has been imposed. This argument works for all such fixed sets A,B, not just an average over these sets.

### 2. Low product strip: the nonzero difference sieve

Take the moving product cutoff

    Z=P exp(6 L^eta).                                           (7)

Since eta<1, Z=P^(1+o(1)) and Z/H tends to zero. Split F into low pairs qr<=Z and high pairs qr>Z. For the low strip, both primes are between sqrt(P) and sqrt(P) exp(6 L^eta); their reciprocal-prime mass is O(L^(eta-1)). One elementary verification is to use dyadic intervals: there are O(1+L^eta) of them, and the PNT bound in each gives reciprocal mass O(1/L). The total ordinary low pair mass over odd n in the window is O(H L^(2eta-2)) by exact odd progression counts H/(2qr)+O(1) and qr<=Z=o(H). Thus no prime short interval theorem is needed for this strip.

We need a sieve bound for the prior-residue weight on this low strip, but only for **nonzero** residues. For s!=0 mod p, every pair counted by C(s) has j-l equal to one of two possible nonzero signed integers d with |d|<p. For each such d, the count of two primes l,l+d in [3,p] satisfies

    C(s) << p (log L)^2/L^2.                                   (8)

For completeness this is the two-linear-form estimate of #131 with both leading coefficients 1, and a nonzero shift bounded by p. Sieve by odd primes v<=z=p^(1/10) not dividing d: there are exactly two forbidden roots mod each v. Selberg square with weights at z has denominator G=sum_(squarefree t<=z) product_(v|t) 2/(v-2), on the allowed primes. The full denominator on all odd primes is >>log^2 z (as shown in #131 by comparing mu^2(t)2^omega(t)/t with the harmonic convolution of tau). Removing primes dividing d loses at most product_(v|d, v odd) (1+2/(v-2)) << (log L)^2 by Mertens on v<=log p and the elementary count of larger distinct divisors of |d|<p. The Selberg weights satisfy |lambda_t|<=3^omega(t); CRT rounding error is O(z^2 log^10(2z)), and the cases where either prime is <=z cost O(z). These errors are o(p/L^2), proving (8) uniformly in d, including the case d odd where parity already makes the pair impossible. This uses an upper sieve, no prime-tuple lower estimate.

There is no term at s=0 in either low or high pair sum, because F(n)=0 there after removing q=p and q=P as above. Without that restriction the exceptional value C(0)=|A intersect B| would invalidate (8); it must not be suppressed by applying a generic nonzero-shift sieve at zero.

By (8) the normalized low numerator in the conditional mean is at most

    O( H L^(2eta-2) * p (log L)^2/L^2 * p/(H |A||B|) )
       = O( L^(a+b+2eta-2) (log L)^2 ).                         (9)

It tends to zero by (1). The ordinary low mean is smaller still. The cutoff is chosen to trade a vanishing logarithmic-exponent strip against exponentially small signed off-zero Fourier errors; no fixed-width exponent strip is dropped using a growing singular-series factor.

### 3. High product strip: actual signed finite-field completion

Define the high score F_hi by restricting the pairs to qr>Z, and

    T_k = sum_(X<n<=X+H, n odd) F_hi(n) e_p(k n).

We prove the following pointwise (in k!=0 mod p, NOT in N) bound:

    |T_k| << X L^3 sqrt(p/Z) + X/sqrt(P) + P.                  (10)

This retains the additive phase through the first Cauchy step, unlike the #151 absolute hybrid lower bound.

Indeed write n=q r v with v a positive odd integer. The high weight is the sum of three separable weights, since w_h(t,u)=min(t,h)+min(u,h)-h. Replace unordered distinct q<r by half of the ordered pair sum, subtracting the diagonal q=r. The absolute cost of this subtraction is O(sum_(q>sqrt P, q<=P)(X/q^2+1))=O(X/sqrt(P)+P); the weight is bounded. Group q,r in dyadic size boxes [Q,2Q),[R,2R) with high primes <p and each weight coefficient of modulus <=1. There are O(L^2) boxes and any nonempty high box has 4QR>Z. For each fixed odd v<=2X/(QR), the r interval at each q is obtained by intersecting the dyadic r range, high prime bounds, qr>Z, and X<qrv<=X+H; it is a single interval (possibly empty). Also v<p eventually, since qr>P and 2X/P=o(p) uniformly on this band, hence kv is nonzero mod p whenever k is. The basic finite-field estimate for any two weights U,V supported on distinct integers modulo p is

    |sum_q sum_r U_q V_r e_p(kv q r)|
           <= sqrt(p) ||U||_2 ||V||_2.                          (11)

To prove (11), take Cauchy on the q weight, enlarge the q-square to all p residues, and expand using additive orthogonality; the inverse of kv modulo p is what makes all off-diagonal r terms vanish. No bound on the prime Fourier coefficients separately is needed.

For the varying r interval depending on q, use a fixed dyadic partition of a containing range of integers of length O(R). Every contiguous subinterval is a disjoint union of at most two dyadic intervals at each size. At a given size, each dyadic r interval has a corresponding subset of q, with each q belonging to at most two such subsets. The r intervals partition a subset of the total r range. Apply (11) to each rectangle and sum using Cauchy across rectangles: at this level the bound is

    sqrt(p) (sum_rect ||U_q||_2^2)^(1/2) (sum_rect ||V_r||_2^2)^(1/2)
         <= sqrt(2p) ||U||_2 ||V||_2 << sqrt(p Q R).

The O(L) dyadic sizes therefore cost only O(L), not a factor depending on the hyperbolic slope. This works for arbitrary r intervals per q, in particular the actual product and height cuts. Sum over v at a cost O(X/(QR)) and over the O(L^2) boxes and three separable weights, using QR>Z/4. This gives (10). We have not replaced the full sieve conductor by a factor in an absolute hybrid moment estimate: (11) is a signed additive finite-field identity after height unrolling in the particular modulus p.

By (5)-(6) the nonzero Fourier contribution to the normalized conditional mean is at most

    O( p/(H sqrt(|A||B|)) sup_(k!=0) |T_k| ).

By the size hypotheses its prefactor is O(L^(1+(a+b)/2)/H). Substituting (10), X/H<=exp(L^eta), and sqrt(p/Z)<=exp(-3L^eta) yields exactly the second and third terms of (4). Boundary and excluded-prime terms were handled in §1. The correction O(p/H) in the denominator of the zero-mode average is harmless since F is pointwise bounded. Together with (9) we obtain (4).

### 4. Exact mean; quantitative score-cap fraction

The ordinary odd n-average of the clipped score (with the full high primes sqrt(P)<q<=P restored) converges to J(K,h) by 3d65d06 Part B, applied to any fixed odd label, for example l=3, shifting the height window by 3. Its pair-only requirement H>=X^(60/73+epsilon) holds with fixed positive slack in (2) for sufficiently large P. The shifted exponent K changes by o(1) (if at an endpoint, the proof of that theorem applies identically in a fixed small neighborhood: all exponents and square/product bounds have strict slack). This input is used only for the unconditioned mean, NOT for distribution of prime labels mod p. This completes (3); including the extra source label P in the full source set costs O(1/m), uniformly since each row has at most three high factors.

For the direct threshold recall D(K)=.212+.8(K-K0). The previous rational certificate (f4a32a0) gave J(K0,h)<=.092501216417, so

    .44 D(K0)-J(K0,h) >= .000778783583.

For K in the central band the fresh bound on the derivative of J is elementary: differentiate in K along t+u=K, t between K-1 and K/2. The integrand is w_h(t,K-t)/(t(K-t)), where w_h<=K-h and t(K-t)>=K-1. Thus

    J'(K,h) <= (K1-h)/(K0-1) * (1-K0/2)
             = .19607142857... < .44*.8.

The strict margin therefore persists uniformly. For B=J_p, (3), the negligible change to the full source set, and Markov on the nonnegative score give at least 56% of the eligible heights below D(K), for large P uniformly. The previous note 3d65d06 proved D(K)<A(K) where A(K) is the threshold after the H++ and AP3 debits. That conditional bridge applies only to sampled heights in the central band (K_N>=K), and excludes BadFamily there at those good heights. No claim of a universal contradiction is made.

## First unsupported estimate / gaps

This theorem genuinely imposes the previous rank residue necessary condition and allows arbitrary large subsets of prior-residue labels. It still averages quotient/height. There may be exceptional N in every residue, or a much sparser set depending on the actual bad-family and deficit conditions; no restriction equivalent to BadFamily has been established. The signed bound (10) applies to a sum over n in a height interval (it gains from the product scale QR>P), not to an isolated N or to general sieve conductors. In particular we cannot use it to assert a pointwise AP2-h* estimate or to avoid the #151 absolute diagonal by simply replacing the modulus with one of its factors. The next missing input is control of the pointwise score at exceptional eligible heights, or further necessary arithmetic information excluding the residual set. No effective global threshold or Goldbach implication.

A fully executable Lean environment was not available (lean/lake absent). The companion's finite-field and interval-mask tests, exact integer reindexing with boundary strips, Fourier identities, and rational margin checks pass. They are diagnostics, not proof of the analytic limits. For P=101,211,503,1009,2003 the conditional scores on an alternating subset of actual prime residues and all source primes were approximately .11043,.09922,.10398,.10633,.10745; they are not the asymptotic J value. The nonzero condition in (8) has explicitly been checked in the numerical high-pair sums. No inference at small P from the asymptotics.

## Quantitative gain (or quantified obstruction)

- Previous local height averages did not condition on the previous prime residue, a subset of density roughly 1/log P. A constant proportion of good unconditioned heights does NOT logically intersect or control that sparse set. The new theorem eliminates this particular conditioning gap **at the mean level**, and is uniform over residue subsets of size p/L^(1+a) for a+b<2(1-eta).
- At K0 conditional average is the actual J~.0924305, versus direct target .212; the uniform ratio proof gives at least 56% eligible heights below the direct cap. This is a statement about the statistic, not a claim of the best witness-density result or a pointwise cost improvement. The old pointwise profile numbers and Lemma Ω remain unchanged.
- The new signed modular completion (10) gives power saving on product boxes with QR>=P^(1+delta), and exponential-in-L^eta saving above the moving cutoff (7); the remaining log-strip is handled by a nonzero-shift upper sieve with an explicit vanishing conditioning error. It uses exact prime residue positions rather than independent-column models, and does not contradict the absolute hybrid obstruction.

## Next action

Try retaining a Fourier transform also in the quotient floor N/p rather than averaging it out: the new identity reveals that the prior-rank filter contributes a positive or general cross-correlation Fourier weight with small L1 norm. A genuine bound at individual exceptional quotients would require keeping the height phase instead of replacing it by X<n<=X+H. Alternatively use a new deterministic necessary rank condition leaving a dense enough set of allowed residues and forcing many bad quotients (not presently proved). Do not turn the conditional mean into a statement about one exceptional height.

Repository audit: base main 6ecb2d8; source #121 3d65d06; issue #1 still 95 comments (last 05:40:58 UTC Dec 29), #151 c8c61c3 (Addendum 3 accepts the absolute hybrid sharpness and signed-completion scope), #150 61f61a9, #122 8eb9fb7, #138 5a97a45. Latest accessible bounded API workflow [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) remains completed successfully Dec 28, prior audited estimate USD 1.408276; previous 52242977483 failed. No new paid run observed, no external paid invocation/rerun initiated, no main modification or merge.
