# Wall II — dynamic longer-prime threshold and endpoint cap-26 gain (cycle 20)

- **Author/lane:** ChatGPT independent sieve referee, for PI Idriss Olivier Bado, 2027-01-02.
- **Source:** PR #121 head `596198640e99c1054fdcea568482736393e82f20`; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`. Sprint transfer artifact `53340432659`; pinned `research/proposals/wallii-transfer-cycle19-20270102.md` §§1–5.
- **Status:** independent audit of the small-conductor analytic chain and explicit parameter extension of its smooth HT4 conclusion; cap-26 consequence inherits smooth HT4 and the switched BV product-slab input. Not a sharp cutoff signed-discrepancy theorem, not an effective P0, no M2/M3 or Goldbach closure.

## 1. Parameter extension

Retain all hypotheses of cycle19 HT4, except replace the uniform b ≥ .6801 by
$$
 b\ge K-1+\delta,qquad \delta>0\text{ fixed}.
$$
For every fixed 0<ε<.01, take λ=1−K/2−ε. Then the same proof gives
$$
 J_\alpha\le {2\over \lambda}\,m\!
 \left(\sum_{q\in\mathcal Q}\alpha_q/q\right)\!
 \left(\sum_{r\in\mathcal R}1/r\right)+o(P/L^3),
$$
uniformly in N,a,b,α in the new domain for every fixed δ,ε. In particular, by letting ε→0 *after* the uniform asymptotics, one obtains the upper envelope with coefficient 2/(1−K/2) and uniform additive o(P/L³). This limit does not establish squarefree signed-discrepancy at the endpoint level.

Proof: in cycle19 §2 Mellin truncation choose H=K−1+h, h=min(.00002,δ/2,ε/2)>0. Arbitrarily many integrations by parts in F yield power-saving error with the number of derivatives depending on h (fixed). Put x=log_P c and z=log_P M, x+z≤λ+o(1). For dyadic conductor/cofactor blocks the hybrid Cauchy inequality of cycle19 §3 has prefactor P^{-x-z+o(1)} and squared factors 1+P^{2x+H−b} and 1+P^{2x+H−(K−b−z)}. Its four exponent branches are:

* −x−z;
* −z+(H−b)/2 ≤ −z−δ/4;
* −z/2+(b−1+h)/2 ≤ −z/2−.04299;
* x−z/2+H−K/2 ≤ −3z/2−ε/2+o(1).

Hence the large-parameter region x+z≥10^-7 still has a fixed power saving. No additional arithmetic input is used.

For smaller x+z, H≤.68002 and H<b; also K−b−z≥5/3−.914−10^-7>.7526. All comparisons in cycle19 §4 are unchanged, in particular the crucial joint mean-values β≥r/2 and α+γ≥r/2. The proof below rechecks those small-conductor comparisons and their reference. All remaining uses of H are upper bounds H≤H0=.681 and cP^{H0}≤P^{H1}, H1=.682. Reducing H only strengthens these hypotheses. The Selberg step and smoothing outer limit need λ bounded away from 0; here λ>.15. Since Σα_q/q and Σ1/r are O(1/L) uniformly, the change of coefficient as ε→0 is O(ε) in units P/L³. Thus limsup sup of the normalized positive discrepancy above coefficient 2/(1−K/2) is at most Cε for each ε>0. This justifies the second limiting assertion, but no claim on an effective choice ε(P).

The restriction b≥K−1+δ is indispensable **for this proof**: if b<K−1 and z=0, the second mixed branch has exponent (H−b)/2>0; this is a quantified obstruction to the large-conductor method, not a counterexample to HT4. For b=K−1 exactly there is no power saving from this mixed branch even as h→0.

## 2. Small-conductor independent audit

Primary source: Matti Jutila, *On a density theorem of H. L. Montgomery for L-functions*, Ann. Acad. Sci. Fennica A.I. 520 (1972), p.3, (1.1), screenshot inspected directly at https://www.acadsci.fi/mathematica/1972/no520pp01-13.pdf#page=3. It gives, in the rectangle σ≤Re s≤1, |Im s|≤T, for the product over χ mod D,
$$
 N(\sigma,T,D)\ll(DT)^{\min(3/(2-\sigma),2/\sigma)(1-\sigma)}(\log DT)^{14}
$$
uniform 1/2≤σ<1, T≥2, integer D≥1. Hence individual primitive χ counts follow without exceptional-zero deletion. At conductor c≤P^{10^-7} and T≤2P^{.681}, cT≤P^{.682} for sufficiently large P. This is a genuine fixed-modulus result, not a misuse of a sum-over-moduli estimate.

For a smooth longer-prime polynomial B, use the explicit formula with weight R^-1 h(t/R)(t/R)^{iy}/log t. Replacing primes by Λ introduces O(R^-1/2+o(1)). Repeated integration by parts gives each nontrivial zero contribution O_A(R^{Reρ−1}(1+|y+Imρ|)^(-A)/log R). The local zero count O(log(c(2+|t|))) gives negligible far-zero sum outside |y+Imρ|≤P^ζ, ζ>0 fixed arbitrarily small. The principal residue decays at |y|≥P^.02. By the same local count, if |B|≥P^{-β}, β<b/2 with uniform positive gap, some nearby zero has real part ≥1−(β+O(ζ))/b. Each such zero can be charged to O(P^ζ) separated ordinates. For P^r such ordinates and threshold ≥.6, the first branch of (1.1) yields
$$
 r\le 3H_1\frac{\beta}{b+\beta}+O(\zeta)+o(1),\qquad
 \beta\ge\frac{rb}{3H_1-r}-O(\zeta)-o(1).
$$
This includes both signs of ordinates; no zero-free strip or GRH.

Rechecked the elementary large-values bound of cycle19 §4: on separated ordinates in an interval of length D²U⁴P^{-κ'}, normalized Gram kernel is O(1/|Δt|) for |Δt|≤c0D by first derivative, and O(√|Δt|/D+1/√|Δt|) for |Δt|≥c0D by second derivative. The latter terms are O(U²P^{-κ'/2}) when that long range exists. A matrix row-sum argument (Cauchy and Gram operator norm via Gershgorin), using coefficient squared norm ≤D P^{o(1)}, yields at most P^{o(1)} U^-2 large values per interval. Subdivision gives r≤max(2u,H0−2d+6u)+arbitrarily small loss for D=P^d,U=P^-u. If 4u>d, ordinary mean-value bound 2u+(H0−d)_+ is dominated by this max. Applied to A and C², this gives lower bounds α≥min(r/2,(r+2a−H0)/6) and γ≥min(r/4,(r+4w−H0)/12). Negative right-hand sides cause no issue.

The small conductor third-derivative estimate γ≥.003−o(1) uses w=K−a−b−z≥.2526, c≤P^10^-7, y∈[P^.02,P^.681]; the two exponent savings are .02/6>.003 and (.2526−10^-7)/2−.681/6>.0127. For low frequencies periods plus Euler subtraction give C−C_cont (principal) or C (nonprincipal) ≪c(1+|y|)/W, saving >.21 even after integrating.

Here is the full branch check (all margins before arbitrarily small losses), with α+γ≥r/2, β≥r/2, γ≥r/6 (C³ length exponent 3w>.681), α≥(r−(H0−a)_+)/2, γ≥r/4−(H0−2w)_+/4.

* If r≤2a−H0−.01, either α≥r/2, giving margin γ≥.003, or α≥(r+2a−H0)/6≥r/3+.01/6. Combining β≥r/2, γ≥r/6 gives margin .01/6.
* If r≥3(H0−a)_++ .01, the ordinary mean square inequalities give margin ≥.01/6.
* Otherwise a<.549 and .309<r<.553 from 2a−H0−.01<r<3(H0−a)_++ .01 and a≥.5.
* If w≥.33, and nontrivial α branch, use γ≥r/4−.00525; margin ≥(.638−.553)/12−.00525>.0018. The trivial α branch gives γ≥.003.
* If w<.33, then b=K−a−w−z>.7876. Trivial α branch gives .003; trivial γ branch with nontrivial α gives margin (.638−.553)/12>.007. With both nontrivial branches the margin is at least (R0−r)/4, R0=(4(a+w)−3H0)/3. If r≤R0−.006 obtain .0015. Otherwise
  R0−(3H1−2b) = 4K/3+2b/3−4z/3−H0−3H1 > .0202,
  so r>3H1−2b+.014. If β≥r/2+.0005, joint AC directly gives .0005. Else β<.277, β<b/2 and 1−β/b>.648, so zero-density gives β−r/2 > .309*.014/(2*2.046)>.00105 (before losses), a contradiction to β<r/2+.0005.

Thus the prior small-conductor margin .0005 is correctly supported and unaffected by changing h and λ. The proof works for smooth B only, not arbitrary coefficients supported there. No new claim of formalized analytic verification.

## 3. Quantified cap-26 consequence

Use the support D26 = { .501≤a≤.647, 1.295≤s=a+b≤1.414 }. As in sprint transfer §10, W26 denotes the normalized actual log(qr)-weighted incidence over this support, divided by mL. Keep the independently derived switched-BV slab bound from `research/proposals/chatgpt-2026-12-29-wall-II-BV-product-slabs.md` as a named dependency.

Choose δ=.00001 fixed, then split at s0(K)=K−1+.647+δ; i.e. 1.313676666…≤s0≤1.32701. The entire upper support has b≥K−1+δ. Dyadic cells crossing the lower boundary can be attached to the lower slab, enlarging it by O(1/L); all asymptotic integral estimates are unchanged by uniform o(1). For upper cells the uniform HT4 o(P/L³) can be summed over O(L²) cells, and divided by m∼P/L, giving o(1). Reciprocal PNT Riemann summation gives
$$
 B_{low}(K)=\int_{1.295}^{s_0(K)}\frac{2s}{s-K+.5}\,ds,\quad
 B_{high}(K)=\frac2{1-K/2}\int_{s_0(K)}^{1.414}\!g(s)\,ds,
$$
where g(s)=log(.647/.501)+log((s−.501)/(s−.647)). Nonnegative density ensures upper bounds across all cells. Low bound relies on switched BV; high bound relies on the smooth HT4 upper envelope, with δ fixed before letting ε↓0.

Since g is convex, the trapezoidal estimate upper-bounds the integral. At K=5/3 its total with B_low is < .887 (exact checker), instead of cycle19's 1.045. At K=1.68 the total <1.123 (was 1.125). Indeed the *actual integral expression* B_low+B_high is increasing in K on this domain: dB_low/dK≥2s0/(s0−K+.5)>17; dB_high/dK≥−2 g(s0)/(1−K/2)>−6.25 since g(s0)<.5. Therefore 1.123+o(1) uniformly on the full K-band. At K=5/3 the required mass 7/6 leaves >7/6−.887=.279666… outside this support, rather than >.121666… in cycle19. These bounds neither prevent redistribution outside D26 nor imply an improved Ω bound, and do not certify any relaxed model that lacks the actual BV/HT4 constraints.

## 4. Verification and first remaining lock

Exact rational log upper bounds via the atanh series (checker). No Lean/lake executable detected this session. No paid calls/reruns. Strongest next technical problem: the uncovered balanced strip b≤K−1 has large-conductor mixed exponent (H−b)/2 which is positive at z=0. To extend the result there needs a genuine improvement (e.g. for mutually restricted two-prime/cofactor bilinear sums), not a sharper choice of Mellin cutoff. Different lanes (signed Type II, deficits, Ω) remain separate.
