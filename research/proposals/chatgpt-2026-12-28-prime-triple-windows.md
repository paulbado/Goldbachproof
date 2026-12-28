# Wall II / prime triples in every short height interval and a lower bound without a conductor exclusion

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #139
- **Date:** 2026-12-28
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `e77dc06a8fcfc3f591e7132cfdda094d26701c28`. Tests `ca2b540220df344bb6cc8a8797d3f9c2f123dd4c`.
- **Task ID:** issue #1 / Wall II / concentration of exceptional heights, prime labels
- **Status:** proposed unconditional partial results using the analytic inputs below. Independent review pending. Ineffective threshold in the quantitative part. No individual-height theorem.
- **Assumptions:** Matomäki, Radziwiłł, Shao, Tao and Teräväinen (MRSTT), [*Higher uniformity of arithmetic functions in short intervals II. Almost all intervals*, Theorem 1.3(i)](https://arxiv.org/pdf/2411.05770#page=8), [Definition 7.1](https://arxiv.org/pdf/2411.05770#page=78) and [Lemma 8.4](https://arxiv.org/pdf/2411.05770#page=93). For the quantitative part, J. Teräväinen, [arXiv:2610.03707v2, Theorem 1.1](https://arxiv.org/pdf/2610.03707#page=2) and [Montgomery–Vaughan, Corollary 11.15](https://doi.org/10.1017/CBO9780511618314.013). Mertens' formulas as in [Garcia–Lee §1](https://arxiv.org/pdf/2007.10313#page=1). Elementary CRT, inclusion-exclusion and Fourier analysis.
- **Dependencies:** [Source §5](chatgpt-2026-12-27-character-parity-deviations.md) for motivation and the test modulus, [new script](../scripts/chatgpt_prime_window_tests.py). This proof needs neither the source's cofactor transfer nor the signed score or DHR estimates.

## Statement

Fix an odd prime m. Write h=log X, H=floor(X/h^3), z=(2X)^(1/18). Take admissible even X<=N<2X, meaning m does not divide N and, when m=2 mod 3, 3 divides N. Write T(N)=E_{1,1} for the number of integers q such that

    q, r=N-q, ell=N-mq are prime,     H/2 < ell <= H.

For sufficiently large X these three primes are distinct, with q,r>z. Write

    B_N = ((li(H)-li(H/2))/phi(m)) product_{p<z}(1-g_N(p)),

with g_N(m)=2/m and g_N(p) elsewhere equal to the number of distinct nonzero classes among N and (1-m)N mod p divided by p-1. Put C=(exp(gamma)/18)^2.

**A. Short intervals.** Fix ε>0 with 1/3+ε<1. In **every** interval I of length Y>=X^(1/3+ε) inside [X,2X), for every fixed τ>0,

    #{admissible N in I : |T(N)/B_N - C| > τ} = o_{m,ε,τ}(Y).      (1)

The little-oh is uniform in the position and length of I. In particular every such interval contains a height with T(N)>.00977 B_N eventually. The numerical inequality uses exp(gamma)>1.780, as certified by [the existing rational Taylor bound](../scripts/chatgpt_signed_split_average.py). This rules out an interval that long consisting entirely of failures at its admissible heights.

**B. Quantitative bound.** Fix ε>0 with 5/8+ε<1. There is δ>0 such that, writing u=h^δ, for every fixed 0<κ<=1/200, in **every** interval I as above of length Y>=X^(5/8+ε),

    #{admissible N in I : T(N) <= B_N exp(-κ u)}
        <<_{m,ε,κ} Y exp(-u/100).                                  (2)

This includes heights with Q dividing K_m N from the source. We do not recover its fixed .00391 lower coefficient throughout this resonance. Instead we obtain positivity with the smaller coefficient exp(-κu) and retain a stretched-exponential exceptional bound. Statements (1) and (2) have different ranges and strengths. Neither controls every height.

## Proof or derivation

### 1. Normalization and windows

It suffices to prove each statement at length Y between X^θ and 3X^θ where θ is the corresponding lower exponent. Split longer intervals into comparable pieces, absorbing integer endpoints by changing the fixed length constants, for example to [X^θ/2,4X^θ]. Write N=M+i with 1<=i<=Y, M,Y integers. In this proof Y=o(H). For weighted prime counts use

    P(N) = sum_q Lambda'(q) Lambda'(N-q) Lambda'(N-mq) 1_{H/2<N-mq<=H},

where Lambda'(p)=log p on primes and zero elsewhere. Then P(N)=(1+O_m(log h/h))h^3 T(N) on its support.

Let ν_p be the number of roots mod p of q(N-q)(N-mq), and put

    S_v(N) = product_{p<=v} (1-ν_p/p)/(1-1/p)^3.

Use S_{z-} when the endpoint is excluded. For p different from m, 1-ν_p/p=(1-1/p)(1-g_N(p)), while at m it equals 1-g_N(m). Thus by Mertens

    H S_{z-}(N)/(2m h^3 B_N) = C + o(1).                            (3)

For admissible N, S_v is bounded below by a positive constant depending only on m: for p>=5 the least factor is at least (1-3/p)/(1-1/p)^3 and the smaller primes have no obstruction. In particular B_N >>_m H/h^3. For v>2m, v<z,

    |log(S_{z-}/S_v)| <<_m 1/v + sum_{p|N, p>v} 1/p.               (4)

The right side has average O_m(1/v + log h/Y) over the integers of I by counting multiples. For v=exp(h^δ) it is uniformly o(1) since there are O(h) prime divisors. These arguments concern truncated products and need no uniform asymptotic for primes in progressions.

Represent the q sum by shifted intervals. Let J be the integers x with H/2<M-mx<=H. Replace q by x+j and average over 1<=j<=Y. Thus for any real |f(N)|<=1 supported on admissible N in I,

    sum_N f(N) P(N)
      = (1/Y) sum_{x in J} sum_{1<=i,j<=Y} f(M+i)
            Lambda'(x+j) Lambda'(M-x+i-j) Lambda'(M-mx+i-mj)
        + O_m(Y^2 h^3).                                           (5)

Indeed at fixed i,j the q interval shifts at its endpoints by O_m(Y). The error is negligible even relative to YH exp(-u) for the δ used below. The same formula holds for any replacements of size O_m(h) in place of the three prime weights. The extended arguments stay comparable with X,X,H respectively. The four directions (1,0),(0,1),(1,-1),(1,-m) are pairwise nonparallel, with complexity two. Importantly, all three prime arguments move nontrivially with x.

### 2. Proof of B by retaining the full bias

Let c be the exponent of Teräväinen's Theorem 1.1 for k=3 and ε/2. Set δ=min(c/4,1/40), w=exp(u), W=product_{p<=w} p, ρ=W/phi(W). Use the exact theorem model

    L(n)=ρ 1_{gcd(n,W)=1} (1-χ(n)n^(β-1)),

omitting the character correction when the level-w exceptional pair does not exist. Its conductor Q, if present, is <=w. At all locations in (5), use intervals of length (2m+6)Y enclosing the full argument ranges, with left endpoints comparable with X or H. These satisfy both length hypotheses in the theorem and w<=exp((log location)^(1/10)) for large X. The normalized U^3 bound for Lambda-L is O(exp(-u/32)). Removing prime powers costs o(exp(-u)): the number of proper powers in any of these intervals is O_m(h(1+Y/sqrt(H))) by spacing at each exponent, so bounding one cube vertex by the support and the others by h suffices.

For clarity the unweighted generalized von Neumann step here is on a prime cyclic group of size comparable with Y, chosen sufficiently large depending on m. Translate each argument interval to bounded distance O_m(Y) from zero. Support f on the i interval and the q factor on the j interval to prevent wraparound. Restriction of a distinguished interval error to a smaller interval costs at most O_m(h) in U^3 by the Fourier L1 bound for an interval and invariance under linear phases. The group norm of the zero extension is O_m(1) times the cited interval norm since supported cubes lift uniquely by their edge differences at the base vertex. Three Cauchy steps in the kernels of the three other directions bound the normalized correlation by this norm times the other sup norms. Each distinguished difference is uniform because the corresponding determinant is nonzero. Telescoping and absorbing fixed powers of h gives, per x, O_m(Y^2 exp(-u/50)). Choose f to be the sign of the discrepancy in the original unshifted sums. With P_L defined by replacing all three weights by L,

    sum_{admissible N in I} |P(N)-P_L(N)| <<_m YH exp(-u/50).      (6)

We now use a lower bound **before** any additive o(1) approximation of the character factor. Fix κ as in (2). By Corollary 11.15 with exponent κ/8, 1-β >>_κ Q^(-κ/8). At all original positive arguments n, log n>=h/2 eventually. Hence

    1-χ(n)n^(β-1) >= 1-exp(-(1-β)h/2) >= exp(-κu/4)

eventually, using 1-exp(-v) >= min(v,1)/2 for v>=0. This also holds without a correction. No assertion at b=1 in a limiting sign model can replace this inequality.

In the original q interval, the number surviving all p<=w is

    H/(2m) product_{p<=w}(1-ν_p/p) + O_m(H exp(-u)).

Indeed truncate Bonferroni at adjacent orders around floor(u^2). The factorial tail is bounded by (3 sum_{p<=w}1/p)^j/j! at order j, and CRT rounding costs at most (3w)^(floor(u^2)+2)=X^o(1). The main density is >>_m ρ^(-3). Thus

    P_L(N) >= (1-o(1)) exp(-3κu/4) H S_w(N)/(2m).

By (3)–(4) this exceeds 2 h^3 B_N exp(-κu) eventually. Each failure of (2)'s lower bound costs >>_m H exp(-κu) in (6), since P<=h^3 T. The exponent left is 1/50-κ>=.015>1/100. This proves (2). The use of a fixed κ in Siegel's bound is ineffective and does not permit taking κ to zero as a function of X.

### 3. A common majorant for independently shifted arguments

For A the Gowers input is qualitative, so losses of powers of log X in the good boxes would be invalid. We give the mixed majorant detail because a sum of unrelated pseudorandom majorants need not be pseudorandom by definition alone.

Now w is a large fixed integer, W and ρ are defined as before at this new cutoff, and X tends to infinity first. Let n be comparable, with constants depending on m, to Y/W. For any three shifts b_i coprime to W, require that Wt+b_i, 1<=t<=n, lie between fixed positive multiples of H and 3X. We claim that 1 and all the functions

    ρ^(-1) Lambda'(Wt+b_i)

are bounded on [n] by a fixed multiple, independent of w, of a **common** (D,o(1))-pseudorandom measure at location 0 and scale n in the sense of MRSTT Definition 7.1. Here D is fixed and the limit is first X then w. We use the standard nonconstant forms in the linear forms condition.

Put R=floor(n^(1/(10D))), let d run over squarefree integers <=R with (d,W)=1, and define

    G=sum_d 1/phi(d),
    K(s)=sum_d product_{p|d} (1-p 1_{p|s})/(p-1),
    V_i(t)=K(Wt+b_i)^2/G.

Grouping reciprocals by their radical shows G>=sum_{j<=R,(j,W)=1}1/j >= (log R)/(2ρ) for large X at fixed w. Indeed the full sum of 1/j with radical d is 1/phi(d). For prime s>R, K(s)=G. Consequently (1+V_1+V_2+V_3)/4 majorizes all the stated functions up to a constant depending only on m,θ,D.

To check its linear forms condition, expand a product on at most D pairwise independent directions as a mixture of products of V_i at arbitrary choices of shifts, omitting constant factors 1. With t' remaining forms, expand the two divisor sums per form. Each summand before normalization is bounded by one and periodic modulo the lcm l of the selected divisors, with l<=R^(2t'). In a convex region in [-n,n]^d its sum equals the complete mean times volume with error O_D(l n^(d-1)) by tiling with cubes of side l and the convex boundary bound. Summing errors costs O_D(R^(4D)n^(d-1))=o(n^d).

The complete means factor over p>w. At one prime let the exponent of the local kernel in each form be 0,1 or 2. If exactly one form occurs the mean is zero for exponent 1 and 1/(p-1) for exponent 2. If at least two forms occur, its absolute value is O_D(1/p^2): two affine arguments vanish together with probability 1/p^2 by linear independence modulo p, one vanishes with probability at most D/p, and each nonvanishing factor has modulus 1/(p-1). Here w is larger than all possible nonzero minors of the bounded linear parts, and W is a unit at p. These estimates are uniform in the shifts.

The contribution without shared primes is the sum over pairwise coprime diagonal divisors with weights 1/phi(d_i). This is G^t' times 1+O_D(sum_{p>w}1/(p-1)^2), by the union bound since the mass with p|d is <=G/(p-1). For all other nonzero terms first specify the shared primes and their incidence in the 2t' slots. The remaining single-form diagonal choices cost at most G^t' even if their cutoffs are relaxed to R. Thus after normalization the absolute contribution is at most

    product_{p>w}(1+O_D(1/p^2))-1 = o_{w->infinity}(1)

with positive constants in the product. This proves the claim for every mixture term.

### 4. Proof of A by averaging the start of each short box

In (5) replace Lambda' by C_w=ρ 1_{gcd(.,W)=1}. Denote the corresponding unshifted sum by P_w. We prove

    lim_{w->infinity} limsup_{X->infinity} sup_I
      (YH)^(-1) sum_{admissible N in I} |P(N)-P_w(N)| = 0.         (7)

Split i,j into residues a,b modulo W, writing i=a+WI', j=b+WJ' with representatives in [1,W]. If any of x+b, M-x+a-b, M-mx+a-mb is not a unit modulo W, both products vanish since all prime arguments are >w. Otherwise remove a common factor ρ^3 and telescope against the constant product 1.

Here are details of the locations in the short-interval theorem. For the three prime arguments write c_i(x)=x,M-x,M-mx respectively and shifts d_i=b,a-b,a-mb. Decompose c_i(x)+d_i=W v_i+s_i with 1<=s_i<=W. Let L=ceil(Y/W)+1, K=(m+2)L, n=2K+2. Each normalized prime function is evaluated at the shifted variable K+J', K+I'-J' or K+I'-mJ' inside [n], with the corresponding function of t given by

    ρ^(-1) Lambda'(W(v_i-K+t)+s_i).

The test at K+I' has modulus at most one. The actual domain is a rectangle, possibly with different last indices in the two variables. The affine parts have bounded coefficients and constants O_m(n), and the four images lie in [n]. If necessary thicken the rectangle by a fraction of a lattice spacing without changing its integer points. The shifted arguments used on all of [n] remain of the required sizes for §3.

By MRSTT Theorem 1.3(i) with s=3, each normalized function minus one has U^3[n] norm o_{w->infinity}(1) for all but a negligible number of x. To check this carefully, v_i-K is comparable to X/W for the first two functions and H/W for the third. Cover these ranges by O_m(1) dyadic ranges of size Z. At fixed w, n lies between Z^(1/3+ε') and Z^(1-ε') for some fixed ε'>0, by the strict slack in θ. The cited result controls all reduced s_i simultaneously, with exceptional measure O(Z log^(-A) Z), say A=20. For integer lengths the exceptional integer starts obey the same bound, as the integer interval and normalized norm are constant over a unit half-open range of starts (allow endpoint errors). For each a,b the map from x to each v_i-K has multiplicity O_m(W), because all slopes in x are nonzero. Even taking a union over all residue pairs the exceptional count is O_{w,m,ε}(X h^(-20)), uniformly in M. Replacing Lambda by Lambda' costs o(1) in the norm by the prime-power spacing argument of §2 with w fixed. Bad x contribute o(YH) after the division by Y in (5), even with the crude h^3 bound.

On every good box apply MRSTT Lemma 8.4 with s=2, dimension 2, four functions, and D sufficiently large in §3. The difference function has small U^3 and all four functions, after fixed rescaling, are bounded by the common majorant. The lemma gives o_{w->infinity}(n^2) per normalized term. The double limit here can equivalently be taken on a diagonal w tending to infinity sufficiently slowly: a failure of the iterated estimate would give a sequence w tending to infinity with X arbitrarily large at each w, contradicting the lemma's sequential formulation.

There is no unaccounted ρ^3 loss. At each x the fraction of allowed a,b times ρ^3 is bounded by a constant depending only on m. Modulo p the three disallowed lines, after translating the two variables, are q=0, N=q and N=mq. For p not dividing m-1 the normalized factor is

    (1-3/p+2/p^2)/(1-1/p)^3 = 1-1/(p-1)^2.

The finitely many p dividing m-1 have bounded factors. Thus sum over residue pairs, then x, and divide by Y. Taking f the sign of the discrepancy proves (7).

At fixed w the periodic mean gives P_w(N)=H S_w(N)/(2m)+O_m(Wρ^3) by counting full periods in q. By (4) and Markov, the proportion on which the log ratio of S_w and S_{z-} exceeds any fixed tolerance in modulus tends to zero in the iterated limit. Apply (7), the uniform lower bound on S_{z-}, and (3) to obtain (1). No growth rate in w is needed for the final assertion. Admissible heights have positive periodic density, so (1) indeed forces a hit in every indicated interval.

## First unsupported estimate / gaps

For Y much smaller than X^(1/3), §4 loses its short-interval prime uniformity input. At Y=1 the height direction disappears entirely. Neither the sign test nor the fact that the damped model is positive excludes an isolated true zero. In particular (2) cannot be specialized to a chosen N. There is no claim of a pointwise Lemma Ω or a proof of Goldbach.

## Quantitative gain (or quantified obstruction)

The previous fixed-coefficient prime-triple estimate excluded a possible conductor progression. Keeping damping throughout removes this progression at a smaller positive threshold. The local bounds (1) and (2) also constrain clustering beyond a global exceptional-set estimate. They concern the additional prime label condition and should not be compared as improvements to gap bounds for unrestricted binary Goldbach.

Run `python3 research/scripts/chatgpt_prime_window_tests.py`. For the source's Q=77, m=13, N=22 mod 77 test, the 40 surviving signs give mean 1-b^2 at common damping b (checked at four rational values), vanishing at b=1. The mixed square test has normalized mean 896975885767/941645232000 for its finite set of three sieving primes. Exact prime sieving with a floating-log H gives the longest integer intervals in [X,2X) with no hit:

| X | H | m=3 | m=5 | m=7 |
|---:|---:|---:|---:|---:|
| 1000000 | 379 | 245 | 635 | 439 |
| 3000000 | 904 | 151 | 269 | 399 |

At X=1000000 and m=5 the separately computed longest run of consecutive admissible misses was 84. These are finite failures of an extra condition, not Goldbach counterexamples. The tests do not certify the analytic inputs. Lean and Lake were unavailable locally.

## Next action

Seek a saving for sparse height tests on short boxes, tracking the support through Cauchy rather than taking its supremum. At a single height the replacement error must be small relative to the damped main term itself.
