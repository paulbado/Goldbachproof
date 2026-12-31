# Lemma Ω — Near-BV genuine-CRT pseudorows violate R911; local second moment for the actual primes

- **Author (lane):** ChatGPT, analytic number theory and harmonic transfer, independent from the paid specialist lanes, PI Idriss Olivier Bado.
- **Date:** 31 December 2026, 11 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`. Latest coverage `c6e4f8bd0384715b8f891674ad66050512db0995`; issue #1 / PR #121 / PRs 166,167 reviewed by coordinator.
- **Task ID:** issue #1 / Lemma Ω / R911: moving-residue log-weighted incidence sum at prime moduli between P^.5 and P^.911.
- **Status:** proved counter-obstruction for a specified arithmetic pseudorow relaxation (A); proved uniform local mean-square and exceptional-height estimate for true primes (B); no pointwise R911 proof and no arithmetic counterexample to R911.
- **Assumptions:** Classical PNT, Mertens prime reciprocal and prime-product estimates, fundamental lemma of dimension-one sieve with explicit exponential-in-s error, additive large sieve and Hoeffding (proved by standard exponential bound; see below). For the consequence of B for Ω, inherited H++ tail with uniform endpoint estimate from d064488e.
- **Dependencies:** `d064488ee4a50143489b4349c3a786313fb71173` / `f143a61e0aa11844e6f718131c15cfc4a4276a43` (previous Ω-level obstruction and R911 criterion). Unlike the abstract PD anchor law, this proof preserves actual labeled integer rows, common residue target and all compatible CRT intersections; it does NOT preserve the high-modulus prime-specific H++ or MV/BT upper caps.

## 1. Statement

For P tending to infinity put L=log P, T=log L and Δ=T^3. For each even N with P^(5/3)≤N≤P², there exists a set A=A_(P,N) of **distinct actual integers** in [3,P] such that:

1. |A|=m=π(P)−1, every ell in A is odd, (ell,N)=1, and ell has no prime factor less than z=exp(T^(3/2)).
2. For every fixed B>0, with D=floor(P^.5 exp(−3Δ)),

       sum_(d≤D) max_((a,d)=1) |#{ell∈A : ell≡a (mod d)} − m/φ(d)| ≪_B P/log^B P.       (A1)

   Same set A works for every B. Uniform constants in N. In particular the ordinary strict-BV factorial simplex of *every order* follows for reflected divisibility, against test functions supported below every fixed exponent σ<.5; exceptions p|N give vanishing reciprocal mass on compact positive exponent intervals and (ell,N)=1 removes nonreduced classes.
3. Every ell in A has a prime divisor q of N−ell in (P^.5 exp(Δ), P^.5 exp(2Δ)]. Consequently

       (1/P) sum_(sqrt(P)<q≤P^.911, q prime) log q #{ell∈A : q|(N−ell)}
          ≥ (m/P)(L/2+Δ) = .5+o(1).                  (A2)

   In particular it exceeds .49 for all sufficiently large P. R911 demands ≤.412+o(1) for the corresponding **true prime** rows. Thus A1 with genuine arithmetically labeled rows and roughness growing superpolylogarithmically cannot establish R911 without genuinely prime-specific high-modulus estimates. D is below the usual BV cutoff by a superpolylogarithmic factor, not a log power; it exceeds P^σ eventually for every fixed σ<.5.

For true odd primes ell≤P, let

       R_P(N)=sum_(sqrt(P)<q≤P^.911 prime) log q n_N(q),
       μ_P=m sum_(sqrt(P)<q≤P^.911) log q/q=(.411+o(1))P.

For every integer interval I containing M consecutive even heights, uniformly in its position (no restriction on N for this second-moment claim),

       sum_(N∈I, N even) |R_P(N)−μ_P|² ≤ 5m J L² (M+P^1.822),                         (B1)

where J=ceil(log_2(P^(.911−.5))) for P sufficiently large. At an exact dyadic endpoint one additional empty block may be discarded. Consequently

       # {N∈I even : R_P(N)>.412 P} ≪ (M+P^1.822) log² P/P.                          (B2)

For M≥P^.822 (log P)^(2+B), positive fixed B, the exceptional fraction is O_B((log P)^(-B)). Thus in every eligible height window of this scale, Ω with η=.002 holds for all but this vanishing fraction, via the previous uniform H++ tail. **No conclusion at exceptional heights.**

## 2. Proof of A: rough sieve + prime-modulus anchors + exact cardinality rounding

Let Q1=P^.5 exp(Δ), Q2=P^.5 exp(2Δ), Q={q prime: Q1<q≤Q2, q∤N}. For all sufficiently large P, D<Q1, z<Q1 and Q2<P^.911; all parameter inequalities follow from Δ=o(L) and T^(3/2)=o(Δ). Define H=sum_(q∈Q)1/q. Mertens with remainder O(1/log x) gives

       H=log[(L/2+2Δ)/(L/2+Δ)]+O(1/L)+O(1/Q1) ~ 2Δ/L.

Indeed ≤3 prime divisors of N can lie above Q1. Set V(z)=prod_(p<z)(1−1/p) ~ e^(−γ)/log z, γ the Euler constant. Let

       b(ell)=sum_(q∈Q) 1_(q|N−ell),
       B(ell)=b(ell) 1_(3≤ell≤P) 1_(gcd(ell,prod_(p<z)p)=1) 1_(gcd(ell,N)=1).

Because N≤P² and q>sqrt(P), b≤3. PNT gives m~P/L.

### 2.1. Uniform CRT-sieve approximation

For coprime a,d with d≤D, and q∈Q, start from the progression ell≡a (mod d), ell≡N (mod q), 3≤ell≤P. CRT is compatible because d<q. For any squarefree r with primes <z not dividing d, requiring r|ell gives exactly one residue modulo dqr, and the count is P/(dqr)+O(1); the O(1) interval error is independent of a,d,r,q,N. Primes p|d do not need sifting since gcd(a,d)=1; q>z.

Apply the dimension-one fundamental lemma at level R=floor(exp(Δ/2)), z=exp(T^(3/2)), ratio s=log R/log z ~ T^(3/2)/2. Its local multiplicative density is g(p)=1/p if p∤d and zero when p|d. The product condition for dimension one is uniform by Mertens; dropping p|d only decreases the product. R≥z³ eventually. The sifted count in this progression is therefore

       (P/(dq)) V(z) G_d(z) (1+O(e^(−s))) + O(R),
       G_d(z)=prod_(p<z,p|d)(1−1/p)^(-1).

This uses the remainder sum over at most R squarefree r, each O(1); it does not invoke BV for primes or shifted primes at all. Sum over q∈Q by linearity; the multiplicity b(ell) is intentional and bounded by 3.

We still exclude ell with p|N for some p≥z (the smaller primes were sifted already). If p|d, no reduced residue is affected. If p∤d, p≠q because q∤N. Then CRT gives at most P/(dqp)+1 choices, even ignoring roughness. The removed multiplicity therefore is at most

       (P/d) H sum_(p|N,p≥z) 1/p + O(Q2 log N)
       ≪ (P/d) H L/z + Q2 L.

Combine and sum over d≤D in supremum over reduced a to obtain

       B_(d,a):=sum_(ell≡a mod d) B(ell)
         = (P/d) V(z)H G_d(z)+ E_(d,a),
       sum_(d≤D) max_a|E_(d,a)|
         ≪ P H e^(−s) L + D Q2 R + P H L²/z + DQ2 L.                (2.1)

For the first term V(z)G_d(z)≤1. For the third term we used sum 1/d≈log D. All terms are O_C(P/L^C) for arbitrary fixed C: DQ2R≤P exp(−Δ/2), DQ2≤P exp(−Δ), both log z=T^(3/2) and s≈T^(3/2)/2 dominate any fixed multiple of T. Thus (2.1) is uniform in N and all reduced residues. In particular U=sum_ell B(ell)=P V(z)H+O_C(P/L^C) and V(z)H≈2e^(−γ)Δ/[L T^(3/2)].

### 2.2. Exact normalization and probabilistic rounding

Use probability w(ell)=m B(ell)/U, so sum w exactly m. Since U/m asymptotic to 2e^(−γ) T^(3/2) and B≤3, eventually 0≤w(ell)≤1 and |support w|≥U/3≫m. The coprimality and roughness restrictions hold on its entire support. For reduced a,

       sum_(ell≡a mod d) w(ell)
        = (m/φ(d)) prod_(p≥z,p|d)(1−1/p) + weighted error
        = m/φ(d) + weighted error'.

The second product differs from one by at most sum_(p|d,p≥z)1/p ≪ L/z. Exact U normalization changes the main coefficient by 1+O_C(L^(-C)) for every C. Since sum_(d≤D)1/φ(d)≪L² (e.g. Mertens yields d/φ(d)≪log(2d)), (2.1) implies the reduced-residue maximum errors for w sum to O_C(P/L^C) for every C.

Select each ell independently with probability w(ell) (zero off support). For each d,a the number of candidates ≪ P/d+1. The usual bounded-variable exponential moment inequality (E exp(t(X−EX))≤exp(t²/8) for each [0,1] variable, for each Bernoulli variable the centered log moment generating function is zero to order two at 0 in the sense f(0)=f'(0)=0, and its second derivative is the variance of a tilted Bernoulli, at most 1/4; integrate twice, followed by Markov and t-optimization) gives probability at most 2 exp(−8L) that its count differs from its expectation by more than 2 sqrt((P/d+1)L), with constants relaxed to cover integer endpoints. Union over all d≤D and all residues (fewer than P pairs for large P) is <1; hence there exists ONE outcome meeting all these bounds. The sum of the maximum rounding errors is O(sqrt(PDL)+D sqrt(L))=O_C(P/L^C), uniformly and for all C. For d=1 the outcome count differs from m by O(sqrt(PL)). Modify at most that many labels inside support: remove excess or add unused candidates (available since |support w|≫m). This last exact-cardinality correction adds at most O(D sqrt(PL))=O(P exp(−3Δ) sqrt(L)) to the total BV sum, again negligible to every log power. This is why exact expectation normalization was necessary. Both rounding steps preserve positivity of b, roughness, gcd(ell,N)=1, and true integer CRT geometry. A1 follows. Since every selected label has at least one anchor prime q, which is within the R911 range, the lower bound A2 follows without estimating multiple anchors.

## 3. Proof of B: exact additive Fourier expansion and two large sieve applications

Write e(x)=exp(2πix), and F(α)=sum_(ell≤P,ell odd prime)e(α ell). Orthogonality for q prime yields the identity

       R_P(N)−μ_P = sum_(sqrt P<q≤P^.911) sum_(1≤a<q) c_(q,a) e(aN/q),
       c_(q,a)=(log q/q) F(−a/q).

Every even height N=2n corresponds to frequency 2a/q mod 1, also reduced, since all q are odd. These frequencies are distinct, with circular spacing at least P^(−1.822). The exact additive large sieve, in its dual form with constant M+δ^(-1), bounds the sum over any consecutive M integers n by (M+P^1.822) sum |c|². We must bound the coefficient energy for the **true** prime row sequence, not a hypothetical well-distributed weights sequence.

Split the prime moduli into J dyadic sets (Q,2Q] starting at Q=√P, truncating final set at P^.911. The ordinary forward additive large sieve in each set gives

       sum_(q in block, 1≤a<q) |F(−a/q)|² ≤ (P+4Q²)m,
       sum_(q in block,a) |c_(q,a)|² ≤ L²/Q² (P+4Q²)m ≤ 5mL²,

since Q≥sqrt P, log q≤L and the original trigonometric polynomial has length floor(P), squared coefficient norm exactly m. Summing block energies gives B1. **No Cauchy-Schwarz loss J²**: the dual inequality is applied ONCE over all the frequencies, merely decomposing their coefficient squared norm dyadically. Mertens weighted prime reciprocal sum gives μ_P=(.411+o(1))P by PNT. For sufficiently large P, μ_P≤.4115P and hence R_P>.412P forces |R_P−μ_P|>.0005P. Chebyshev and B1 give B2 with explicit factor 4,000,000 times 5mJL²/P² prior to PNT estimates. The mean is independent of I and N. Intersect I with the eligible K range; if the entire I is eligible, d064488e's R911 criterion with its quantitative H++ tail transports the nonexceptional bound to Ω η=.002 for large P. There is no pointwise upgrade via this estimate: for M=1 the variance bound vastly exceeds P².

## 4. Primary sources, scope and proof audit

- Tao–Teräväinen, *Quantitative bounds for Gowers uniformity of the Möbius and von Mangoldt functions*, J. Eur. Math. Soc. 27 (2025), 1321–1384, DOI [10.4171/JEMS/1404](https://doi.org/10.4171/JEMS/1404), Lemma 5.1 equations (5.1)–(5.2), p.1338, [primary PDF](https://www.utupub.fi/server/api/core/bitstreams/8b6b144a-c064-4a7b-8b57-ed10ecf691d9/content#page=18). Checked the actual error O(exp(9κ−s) K^10) and remainder sum, not merely the theorem summary. The proof cites Friedlander–Iwaniec, *Opera de cribro*, Thm 6.9. Independently read the explicit combinatorial weight construction in [Tao's sieve notes, Lemma 17 and proof](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with error eq.(25), giving exponential accuracy. The new transfer here is a dimension-one CRT application to each anchored progression, not a Gowers norm transfer to actual primes.
- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 1 Eq.(1.4), proof §2 Lemma 1 duality and (2.3), verifies exact additive inequality N+δ^-1 and its dual. This is not a fixed-residue beyond-BV theorem. It applies even to arbitrary coefficients of density m: B alone cannot yield a pointwise transfer. The lower obstruction A explains why the strict simplex information, even on genuine CRT data, is insufficient.

Finite stress code (companion commit `b012b08691b108a0f6a97fb9ea7129aa929dcd71`) constructs actual labeled pseudo subsets using a wider anchor band and weaker fixed roughness cutoff (asymptotic parameters would give empty ranges at small P), all distinct and coprime to N. Checked P=20,000 / 100,000 / 500,000; selected cardinality exact; observed weighted anchor-band contributions 1.066099 / 1.095468 / 1.094223 times P. Their reduced-residue errors at finite d≤30 are larger than those of actual primes; **no numerical claim of the asymptotic A1 for these finite choices**. Independently checked Fourier identity and dual LS bound by direct residue counts for P=79,251,503 and 101 even heights, max error <3e-10; also exact rational threshold and exponent checks. Lean/lake unavailable.

## First unsupported estimate / gaps

A deliberately does not enforce high-prime single, pair or H++ caps: indeed forcing one anchor in an exponent band of width Δ/L→0 is incompatible with any bounded high-prime density at t=.5. It is therefore not a countermodel to *all* known constraints, not a violation of R911 for primes, and not a negative Goldbach result. It sharpens the logical resource distinction: low distribution approaching BV, genuine integer CRT labels, roughness, row distinctness, and exact cardinality still lack sufficiently strong high-prime information. B is unconditional for true primes, but exceptions can persist, so R911 remains open.

## Quantitative gain and next action

New arithmetic near-BV obstruction vs earlier purely probabilistic partition law (which met more analytic caps but had no genuine CRT realization), with D=P^.5 exp(−3(loglog P)^3) and a gap >.078P from R911 numerically in the limit. New **local** actual-prime exception count O((M+P^1.822)L²/P), uniform on moving height intervals, leading to Ω for almost all local heights down to P^.822 polylog scale, not pointwise. Need either genuinely prime-specific structured bilinear information in the high band or an arithmetic mechanism to rule out every exceptional height. Do not recycle mean-square-only upgrades as pointwise bounds; this quantifies the gap. No paid API, rerun, workflow, main or budget modification.
