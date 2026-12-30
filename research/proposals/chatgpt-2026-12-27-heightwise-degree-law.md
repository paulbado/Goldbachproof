# Wall II / a degree law at individual heights outside a logarithmically small exceptional set

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `e3c5445fa89ed560c137a713b521c3ee9c79aafe`. Certificate `ec98afaf6ec164cb06ea1834f084909c9a5d8206`.
- **Task ID:** issue #1 / Wall II / deviations of the signed (3,4) contribution
- **Status:** proposed unconditional partial theorem using a recent preprint. Independent review pending. Ineffective threshold. No uniform conclusion on the exceptional heights.
- **Assumptions:** J. Teräväinen, [*Quantitative Gowers uniformity of the primes in intervals of length X^{5/8+ε}*, arXiv:2610.03707v2, Theorem 1.1](https://arxiv.org/pdf/2610.03707v2#page=2), used only on dyadic intervals with k=3. Montgomery–Vaughan, [*Multiplicative Number Theory I*, Corollary 11.15](https://doi.org/10.1017/CBO9780511618314.013) on a real zero. Mertens' reciprocal-prime and product formulas as displayed in [Garcia–Lee §1](https://arxiv.org/pdf/2007.10313#page=1). Elementary Fourier analysis, Cauchy–Schwarz and Dirichlet approximation. No distribution assumption on the exceptional heights.
- **Dependencies:** [Source](chatgpt-2026-12-27-signed-split-average.md) for the score and its rational integral bounds only. [New verifier](../scripts/chatgpt_heightwise_degrees.py) imports the [source verifier](../scripts/chatgpt_signed_split_average.py). The degree theorem does not require the DHR or switching proposals.

## Statement

Fix an odd prime m, write h=log X, H=floor(X/h^3), z=(2X)^(1/18). The admissible N are even in [X,2X), with m not dividing N and with 3 dividing N if m=2 mod 3. Count prime labels H/2<ell<=H with ell=N mod m and put

    q=(N-ell)/m,    r=N-q,    ell=r-(m-1)q.

In E require ell*q*r squarefree and all prime factors of qr >=z. Let E_{k,l} denote the count with Omega(q)=k and Omega(r)=l. As in the source set

    B_N=((li(H)-li(H/2))/phi(m)) product_{p<z}(1-g_N(p)),

where g_N(m)=2/m and elsewhere g_N(p) is the number of distinct nonzero residues among N and (1-m)N modulo p, divided by p-1.

Let D_1(v)=1 for v>=1. For k>=2 define D_k(v) by integrating

    dt_1 ... dt_{k-1}/(t_1 ... t_k),
    1/v <= t_1 <= ... <= t_{k-1} <= t_k = 1-sum_{i<k} t_i.

Put D_k=D_k(18). For fixed A>0, outside O_{m,A}(X/h^A) admissible heights, simultaneously for 1<=k,l<=17,

    E_{k,l}/B_N = (exp(gamma)/18)^2 D_k D_l + o(1).               (1)

The error tends uniformly to zero off the exceptional set. The same holds for finitely many fixed boxes in the first k-1 and l-1 increasingly ordered exponent coordinates log p/h, replacing D by restricted integrals. Constants may then depend on the boxes. In particular, for sufficiently large X outside such a set,

    E_{1,1} > .00977 B_N,
    .65777 B_N < L_N = sum_{k+l<=6} E_{k,l} < .66000 B_N.         (2)

For J_N the union of (3,4) and (4,3), let Z=R-b be the signed score of the source. Then on the same terms,

    sum_{J_N} Z < -.00721 B_N,     sum_{J_N} max(0,Z) < .01923 B_N. (3)

The previous result only bounded ratios of sums over intervals. Here the exception count comes from testing against an arbitrary sign depending on N. The argument also yields primes on both sides for almost all admissible heights, with the additional prime constraint on ell. The latter assertion alone needs only §§1, 2 and 5 below.

## Proof or derivation

### 1. A prime replacement valid against an arbitrary height test

Throughout, an arbitrarily large **fixed** saving h^(-C) can be requested by taking w=h^B with B=B(C) sufficiently large and fixed. Let

    W=product_{p<=w} p,     rho=W/phi(W),     C_w(u)=rho 1_{(u,W)=1}.

On (Y,2Y] with X^(1/20)<=Y<=4X, Theorem 1.1 above gives the normalized U^3 bound w^(-1/32)+exp(-(log Y)^c) up to a constant for Lambda minus the Siegel model. Indeed take the short-interval length equal to Y and ε=1/8. The model's possible correction is bounded by rho exp(-c_B sqrt(h)): its conductor is <=w, so Corollary 11.15 applied with exponent 1/(2B) gives 1-beta >>_B h^(-1/2). The allowed upper bound exp((log Y)^(1/10)) for w eventually holds. Thus Lambda-C_w on this interval has normalized U^3 norm O(h^(-C-10)) if B is sufficiently large. This step is ineffective.

Here is the exact use of the norm. In each application one of the other arguments is y itself after absorbing an affine change of variable. Consider a double sum in variables s,y of size O_m(Y), with the distinguished factor at s and three other bounded functions on affine forms in s,y, all four directions pairwise nonparallel with bounded integer coefficients. Include the range of y in one of the other factors when that factor is a function of y. Pass to a prime cyclic group of order between K_m Y and 2K_m Y with K_m sufficiently large. Translate away constant terms inside each function and extend from bounded argument ranges by zero. The s and y supports prevent wraparound. The U^3 norm of the zero extension of the distinguished dyadic interval error is O_m(h^(-C-10)): cubes in that interval lift uniquely to integer cubes by taking edge differences at the base vertex, and the interval cube count is O(Y^4).

The absolute value of the average of the product is bounded by that group norm times the three sup norms. Indeed normalize the other functions, then successively average over translations in the kernel of each of the three linear parts and apply Cauchy–Schwarz to remove that function and its translates. Each resulting difference of s is independent and uniform because the corresponding direction is nonparallel to s. After three steps this is the eighth power of the U^3 norm. Restricting s to a subinterval and multiplying by 1/log s costs at most O_m(h) by Fourier expansion of the interval (geometric sum and harmonic series), partial summation and invariance under a linear phase. Prime powers contribute O_m(Y^(3/2) h^2) before the other sup norms. Consequently replacing the prime indicator by C_w(s)/log s costs O_m(Y^2 h^(-C)) in the sum even with the other three functions bounded by O_m(h) each. We can increase B to fund any fixed additional logarithmic losses.

### 2. Isolate the largest primes

Fix the two degrees and boxes. Work on the rectangle q,r in I=[X/(2m),2X], with a height test f(q+r) supported on admissible N, |f|<=1, and impose the ell interval. This contains all required pairs for large X. At first require distinct prime factors within each side only. Any cross coincidence forces ell to divide q since ell is prime and larger than m. Counting q for each ell costs O_m(X+H) pairs in total, negligible at any fixed logarithmic saving.

First replace the prime indicator on ell using §1 with s=ell, y=q and other arguments q, (m-1)q+ell, mq+ell. Use dyadic pieces and a group of size comparable with X here since q can be larger than H. The group norm only decreases by the additional interval-to-group scaling, and the bound O_m(X^2 h^(-C)) suffices.

On a side v of degree k>=2 write v=P s with P a product of k-1 strictly increasing primes >=z in the required box and s a prime exceeding their maximum p_max(P). For k=1 set P=1 and just use v in I. For each P restrict s by Ps in I and s>p_max(P) when applicable. All nonempty ranges have X/P >>_m X^(1/18), and s is comparable with X/P. When v=q, split N=a+P y, 0<=a<P. The other arguments are

    a+P y,    a+P(y-s),    a+P(y-ms).

When v=r the last argument instead is (1-m)a+P((1-m)y+ms). In each case absorb a and P inside the three functions. The resulting four directions satisfy §1, with y restricted by the test on N. This rescaling is necessary to avoid a loss depending on P. The cost summed over residues and P is

    << X^2 h^(-C) sum_P 1/P <<_m X^2 h^(-C)

by Mertens. Apply the replacement on both sides successively. The first replaced side remains bounded by O_m(h): the possible P dividing an integer in I are subsets of its at most 18 distinct prime factors >=z, and rho=O(log w). Terms with side degree one now have the desired final form.

### 3. Remove the divisor variable at Fourier precision

For either side of degree k>=2 define, on I,

    a(v) = sum_{P|v, v/P>p_max(P)} C_w(v/P)/log(v/P),
    u(v) = sum_{P, v/P>p_max(P)} 1/(P log(v/P)).

The same prime-product and box restrictions on P apply in both expressions. The second sum has **no divisibility restriction**. Use u(v)=1/log v for degree one. Extend all these functions by zero outside I. By Mertens and monotonicity on each summand's support, u has sup norm and total variation O_m(1/h). Put t=log h. We claim

    sup_alpha |sum_v (a(v)-C_w(v)u(v)) e(alpha v)| << X exp(-t^3), (4)

where e(x)=exp(2 pi i x). All implicit constants may depend on the fixed m, B and the requested saving. The scales here separate the Fourier cost of the later ell expansion from the earlier U^3 replacement.

To prove (4), truncate inclusion-exclusion in C_w at b=floor(t^4) prime factors. On intervals in [1,T] the L1 cost is at most

    rho T (sum_{p<=w} 1/p)^(b+1)/(b+1)!,

by the Bonferroni remainder. This is O(T exp(-2t^3)) by Mertens. For a sum over P use T=2X/P and sum the reciprocal masses. The divisors d in the expansion satisfy d<=w^b<=exp(B t^5).

Let D=ceil(exp(t^7)). On |alpha-a_0/j|<=2D/X, (a_0,j)=1, j<=D, fix P,d. In the first sum the rational phase along s divisible by d has mean 1_{j|d} since P is coprime to j. In the second sum the same is true along v divisible by d. The partial sum discrepancy from the mean on each progression is O(j). By partial summation or summing by residue classes, both expressions for this P,d, before the common signed coefficient, equal

    1_{j|d}/d integral_{v in I, v>P p_max(P)} e((alpha-a_0/j)v) dv/(P log(v/P))

up to O_m(j(1+D)). The change of variable v=Ps accounts for the P in the integral. Since P<=2X/z, the sum of all such errors is X^(1-1/18+o(1)).

Off these arcs take a Dirichlet approximant of denominator D<j<=X/D and error <=1/j^2. For the first sum use the **untruncated** bilinear expression in dyadic blocks P of size M, s of size T, MT comparable with X. Cauchy in s followed by enlargement to all integers s after squaring gives the square bound

    <<_m h^2 M T [ T + (1+M/j)(T+j log(2j)) ].

Indeed the coefficient of each P is at most one. For a pair P,P' the s restrictions intersect in an interval. Bound the inner geometric sum by min(O(T),1/||alpha(P-P')||), with the diagonal counted separately. Fractional parts in blocks of floor(j/2) consecutive differences are separated by >=1/(2j). Both M,T are >>_m X^(1/18), so even after O(h^2) blocks the result is o(X exp(-t^3)). For C_w(v)u(v) use the truncated expansion and ||d alpha||>2D/X for d<=w^b: otherwise alpha is on an excluded arc after reducing the fraction. Geometric summation with the variation bound finishes (4).

### 4. Why a Fourier estimate suffices with a height test

Expand only C_w(ell) at b=floor(t^(3/2)) this time. The same L1 calculation on the ell interval gives an error O_C(X^2 h^(-C)) after summing the other variable and allowing their polylogarithmic bounds. Write each divisibility condition d|ell as the average of its d additive characters. The sum of absolute Fourier coefficients is <=rho w^b. The cost is at most exp(O_B(t^(5/2))) and the Bonferroni tail is still smaller than every h^(-C).

For each character, expand the ell interval times 1/log ell by Fourier inversion on a cyclic group of size comparable with X, large enough for ell=r-(m-1)q. The Fourier L1 norm of this weighted interval in normalized coefficients is O_m(h). Each phase separates in q,r. With delta the difference in (4), the remaining sum has the form

    sum_{q,r} delta(q) e(alpha q) b_1(r) e(beta r) f(q+r)

or its transpose. Parseval and Cauchy bound this by the Fourier supremum in (4) times the counting L2 norms of b_1 and f, whose product is O_m(Xh). Thus both a variables can be replaced by C_w u with total error O_C(X^2 h^(-C)). Restore the exact ell model by the same L1 estimate. The exponent B was chosen before (4), with all subsequent estimates valid for any such fixed B.

In particular if M_N is the sum over integer q with r=N-q and ell=N-mq in (H/2,H] of

    C_w(q) C_w(r) C_w(ell) u_q(q) u_r(r) / log ell,

then taking f to be the sign of the discrepancy proves

    sum_{admissible N} |E_{k,l}-M_N| <<_{m,C} X^2 h^(-C).          (5)

The notation here includes the chosen boxes. One must take signs before passing to the model. A bound for an unsigned average of the discrepancies without absolute values would be insufficient.

### 5. Pointwise evaluation of the model

Uniformly for v in I, h u(v)=D_k(box)+o(1). Indeed the reciprocal prime measures in log coordinates tend to dt/t by Mertens. Equal primes have vanishing reciprocal mass, the shift from z contributes o(1), the ordering cutoff moves by O_m(1/h) across a null hyperplane, and the last factor h/log(v/P) approaches 1/(1-sum t_i) uniformly on the summation domain, where the denominator is bounded away from zero. Degree one is immediate. Also log ell is asymptotic to h.

For each fixed admissible N let nu_p count distinct roots of q(N-q)(N-mq) modulo p. On the q interval of length H/(2m), sieve out these roots for p<=w. Bonferroni through floor(t^2) factors gives, for any fixed C, a surviving count

    H/(2m) product_{p<=w}(1-nu_p/p) + O_{m,C}(X h^(-C)).

Indeed the level-j density is at most (3 sum_{p<=w}1/p)^j/j!, and the total CRT rounding error through one extra level is at most (3w)^(floor(t^2)+2)=X^o(1). This argument is applied to the unweighted survivors before using the uniform approximation to u. For p other than m the root count gives

    1-nu_p/p = (1-1/p)(1-g_N(p)).

At m the left side is 1-2/m=1-g_N(m), producing the extra factor m/phi(m). For w<p<z the product of (1-g_N(p))/(1-1/p)^2 tends uniformly to one: the ordinary factors differ by O(1/p^2), while the exceptional factors at divisors of N cost O(h/w) in the logarithm, with B>2. Hence

    rho^3 H/(2m h^3) product_{p<=w}(1-nu_p/p)
        = ((exp(gamma)/18)^2 + o(1)) B_N.

Here log z ~ h/18 and li(H)-li(H/2) ~ H/(2h). Also B_N >>_m X/h^6 uniformly by the same convergent product comparison and admissibility at the small primes. This proves the model asymptotic, including when a box has zero limiting mass. Applying (5) with C>A+8 removes O_{m,A}(X/h^A) heights for an error threshold B_N/h. This proves (1).

### 6. Constants and signed scores

With D_k(v)=0 for v<k, fixing the smallest exponent and rescaling the others to sum one gives

    D_k(v) = integral_{k-1}^{v-1} D_{k-1}(u) du/u     (v>=k>=2).

In fact u=(1-t_1)/t_1. Thus the masses are nondecreasing. On each grid step [j/n,(j+1)/n] take the lower left value divided by j+1 and the upper right value divided by j. The verifier uses n=10000 with outward rounding at 10^15 and the source's 1.780<exp(gamma)<1.782. For (exp(gamma)/18)^2 times the sum of D_k D_l through k+l<=6, this gives bounds .65777740 and .65933466 rounded outward. This proves (2) with slack.

For (3), on (3,4) mark t_i<=.14, set n equal to the total number of marks and d(x)=(.12-x)/.38. The limiting expression is

    15/19 - sum (t_i-.38)_+/.38 - .0041 binom(n,3)
    + sum_{marked cross pairs x,y} min(.17,2/19+d(x),2/19+d(y),
                                       1/19+(d(x)+d(y))/2).

The finite score includes the additive correction log(qr/X^2)/(.38 h). The last exponent on each side differs from its limiting coordinate by O_m(1/h). Since the largest exponent cannot be marked for these degrees, all discontinuities are confined to null boundaries in the box coordinates. Use fixed upper and lower box approximations to accuracy smaller than the strict margins in the source's §4, taking a finite union of exceptional sets. The two orientations give the factor two as in that source. This yields (3), without requiring any uniformity in a growing mesh.

## First unsupported estimate / gaps

The sign-test argument loses the exceptional heights. For a single N the two-variable U^3 estimate has no free average in the height direction. In particular (5) can tolerate a discrepancy of order B_N concentrated at one height, for every fixed C. Neither C nor m can be allowed to grow by this proof. The first missing bound for (3) at the source's target is an upper deviation under .03339 B_N from the signed limiting prediction at the remaining heights, or another argument excluding L_N=0 there. No effective threshold, uniform Lemma Ω or proof of Goldbach follows.

## Quantitative gain (or quantified obstruction)

At most O_{m,A}(X/log^A X) heights violate the indicated signed bounds or the six-factor population lower bound, for each fixed A. This improves the interval mean statement in a different direction from power-saving estimates for other exceptional sets. It applies to every fixed degree split with its local normalization. The constants come from the limiting measures, not a numerical sample.

Run `python3 research/scripts/chatgpt_heightwise_degrees.py` beside the previous verifier. All 2520 finite local comparisons passed. Finite failures of the prime triple were sought with the actual ell window. At X=1000000, H=379, for m=3,5,7 respectively, 260426 of 333333, 90310 of 133334 and 360904 of 428571 admissible heights had E_{1,1}=0. These finite zeros concern the extra prime label restriction and are not Goldbach counterexamples. The arithmetic test uses floating logs for H. Lean and Lake were unavailable locally.

## Next action

For a putative exceptional set, preserve its size in the three Cauchy steps of §1 and the Fourier pairing in §4. A test concentrated on one height would require a different saving from (5). Check any new exceptional-set transfer against the same fixed m, the actual ell window and the signed weights.
