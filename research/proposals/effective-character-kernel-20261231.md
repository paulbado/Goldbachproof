# Mur II — effectivity without deleting the exceptional prime

- **Author (lane):** ChatGPT coordinator / PI Idriss Olivier Bado, 31 Dec 2026, 14 UTC; independent of paid lanes.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head at start 2eb63f34a1755798657306817b83a0827441da08.
- **Task ID:** issue #1 / PR #121, quantitative pointwise cofactor switch.
- **Status:** new effective asymptotic upper-bound transfer and finite Selberg coefficient lemma, proposed for independent referee review. No numerical threshold or proof of Wall II.
- **Dependencies:** 684e5e00edcd5842667636b36d8ff0427ee56bad (arbitrary bounded cofactor weights), 37d1b130aa6e6f94457ca700e03f39eeddb01f36 (singular harmonic insertion), 28ecce259 (effective switch via exceptional-prime deletion; replaced here).
- **Primary references:** Montgomery–Vaughan, *Multiplicative Number Theory I: Classical Theory*, Theorem 11.16, (11.23)–(11.24), pp. 378–380, https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=397 (individual primitive-character PNT with its own possible exceptional zero, not a bound inferred from nonexceptional moduli); Johnston, arXiv:2510.10853 / Mathematika DOI 10.1112/mtk.70129, Lemmas 3.2–3.3, https://borowiecki.dev/pdf/2510.10853 (Landau–Page and effective lower bound on 1−β); Sedunova, JTNB 31 (2019), Prop. 1.3 https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1098.pdf (effective Vaughan mean value). No Siegel ineffectivity is used. Do not use Johnston's Lemma 3.4 to pass from large moduli to large primitive conductors.

## Statement

Let P tend to infinity through primes, P<N<P² even, L=log P, m=π(P)−1, fixed 0<κ<1/2. Every 0≤F(v)≤M supported on positive odd integers v≤P^(1/2−κ) satisfies uniformly in N and F
```
1/m Σ_{ell odd prime≤P} Σ_{sqrt(P)<q<r≤P prime, qr|N−ell} F((N−ell)/(qr))
 ≤ (1/L) Σ_v F(v) H(log_P v) R_N(v)
   + O_eff,κ(M(1+log L)^3/L).
```
Here H(w)=2/(1/2−w) and R_N(v)=0 for (v,N)>1, otherwise the singular harmonic weight of 684e5e00 and 37d1b130:
S_N/v times ∏_{p>2,p|v}(p−1)/(p−2). The same upper bound holds for the canonical complete high-product cofactor on multi-high rows. Relative to 28ecce259, the extra O(M/log log P) deletion loss disappears; no exceptional prime or label is removed (apart from the standard ell|N exception). This is not a quantitative improvement to the limiting Wall II constant.

## Proof or derivation

### 1. Effective BV with one exact twisted term, all reduced residues

Fix A>0, choose b integer ≥A+10, x large, l=log x, R=l^b, D=sqrt(x)/l^b, Q=l^(3b+10). Every constant below is effective. By Landau–Page, among primitive characters of conductors ≤Q there is at most one primitive quadratic χ_f with real zero β>1−c/log Q (c absolute effective). Retain it only if l^(3/2)<f≤R. If f>R it is included in the ordinary large-conductor Vaughan estimate. If f≤l^(3/2), the effective classical zero separation 1−β ≫ f^(−1/2)(log(2f))^(−2), even in this weaker form than the effective bound used in Johnston Lemma 3.3, yields exp(−(1−β)log y) ≪_B l^(−B) for every fixed B and sqrt(x)≤y≤x. For all other primitive low conductors r≤R any real exceptional zero is separated by c/log Q; its contribution is also smaller than every fixed log power. The individual primitive-character formula of MV Thm 11.16 holds in the range r≤exp(c' sqrt(log y)) for sqrt(x)≤y≤x, for sufficiently large effective x; its error O(y exp(−c'' sqrt(log y))) is effective and the exceptional term belongs only to the corresponding primitive character. The principal character is estimated by the effective prime number theorem. For y<sqrt(x), the elementary O(sqrt(x)l) estimate suffices. Thus for every fixed B the low primitive sums other than χ_f have error O_eff,B,b(x/l^B) uniformly in y≤x.

Expand ψ(y;d,a) for (a,d)=1 by characters; inducing to primitive characters loses O(ω(d)l) per character, and the coefficient of a retained χ_f is exactly χ_f(a)1_{f|d}/φ(d). The maximum over a,y after subtracting that term is bounded by the sum over inducing primitive conductors. For conductor r, Σ_{d≤D:r|d}1/φ(d) ≪ l/φ(r), by φ(rh)≥φ(r)φ(h) and Σ_{h≤D}1/φ(h)≪l. The aggregate induction error is O(Dl²). Small primitive conductors contribute O_eff(l R x/l^B), negligible by choice of B>b+A+3. For the high primitive conductors use h(r)=(r/φ(r))Σ_{χ primitive mod r} max_{y≤x}|ψ(y,χ)|. Sedunova Prop. 1.3, with ε=.01, gives Σ_{r≤t}h(r)≪_eff (x+t²sqrt(x)+t x^(13/14+.01))l². Partial summation therefore gives
```
l Σ_{R<r≤D} h(r)/r
 ≪_eff (x/R + D sqrt(x) + x^(13/14+.01)(1+log D))l³.
```
This is O_eff(x/l^(b−3)). This argument is over primitive conductors, not moduli. Removing prime powers in ψ and in its twisted term costs O(D sqrt(x) l²) in aggregate; the partial summation to π retains the **exact** twist T_f(x)=Σ_{p≤x}χ_f(p) and incurs no further log loss. We have
```
E_d=max_{(a,d)=1}|π(x;d,a)−li(x)/φ(d)
                   −1_{f|d}χ_f(a) T_f(x)/φ(d)|,
Σ_{d≤D}E_d ≪_eff,A x/l^A.                                      (1)
```
If there is no retained χ_f, omit the last term. Note |T_f(x)|≤π(x), no sign assertion. Trivial E_d≪x τ(d)/d (d≤D); divisor-weight insertion in (1) follows from Cauchy–Schwarz and fixed divisor-power harmonic bounds, with A increased as necessary. This also handles nonsquarefree moduli. Thus the error remains effectively small with the bounded Selberg divisor coefficients below.

### 2. Finite mixed-coefficient inequality for the Selberg square

Let z≥1, and allowed primes p≤z odd, not dividing N. Let v be odd, (v,N)=1, α_p=φ(v)/φ(vp) (1/p if p|v, 1/(p−1) otherwise), and g_p=α_p/(1−α_p)≤1. Introduce independent Bernoulli variables X_p of means α_p, with X_d=∏_{p|d}X_p, Y_d=∏_{p|d}(α_p−X_p)/(1−α_p) and g(d)=∏_{p|d}g_p for squarefree d on the allowed support. Set G=Σ_{d≤z}g(d). Orthogonality gives E(Y_dY_e)=0 when d≠e, E Y_d²=g(d). Thus L(X)=G^(−1)Σ_{d≤z}Y_d=Σ_{a≤z}λ_a X_a has L(0)=1 and E L²=1/G. This is the usual optimal Selberg polynomial by Cauchy–Schwarz in the orthogonal basis. Expansion gives |λ_a|≤∏_{p|a}(1−α_p)^(-1)≤2^ω(a), since the sum of g(j) for j≤z/a coprime to a is at most G.

For squarefree r put Q_r=Σ_{a,b≤z:r|[a,b]}λ_aλ_b α([a,b]), where α(k)=∏_{p|k}α_p. We prove
```
 |Q_r| ≤ G^(-1)∏_{p|r} α_p(4+(1+g_p)^2)
       ≤ G^(-1)∏_{p|r}(12/p).                              (2)
```
If r includes a prime outside the allowed set the sum is zero (use the second form). Indeed expectation of L² as a function of Bernoulli means, with λ fixed, is multi-affine. Its mixed difference over p|r selects exactly the lcm terms divisible by r. For S⊆{p:p|r} let L_S be L evaluated with X_p=1 on S and 0 on its complement within r, leaving all outside variables Bernoulli. Then Q_r=(∏α_p)Σ_S(−1)^(ω(r)−|S|) E_out L_S². For outside squarefree d≤z coprime to r its Y_d coefficient in G L_S is A_S(d)=Σ_{j|r:jd≤z}Y_j(X_S). Local values −1 on S and g_p elsewhere yield |A_S(d)|≤2^|S| ∏_{p|r,p∉S}(1+g_p). By outside orthogonality, E_out L_S²≤G^(-1)4^|S| ∏_{p|r,p∉S}(1+g_p)^2. Sum over S to prove (2), using α_p≤1/(p−1), g_p≤1 and 8/(p−1)≤12/p for p≥3. The exact coefficient for r=1 is 1/G. This controls the signed Selberg coefficients, without an unjustified termwise deletion.

### 3. Apply (2) to the switched cofactor sieve

Take x=P, z_v=floor((sqrt(P)/(v L^b))^(1/2)), growing at least as P^(κ/2)/(2L^(b/2)). Labels ell≡N mod v for which (N−ell)/v is a product of two high primes satisfy X_p=0 for every allowed p≤z_v, with X_p now the indicator p|((N−ell)/v). Thus L(X)²=1 there and L²≥0 on all labels. For the canonical case the quotient is a product of all distinct high factors (at most three), also with no small prime. Count each ell,v once; the unordered pair is uniquely determined by its product, and the canonical multi-high divisor by definition. Remove ell|N at cost O(M log P/m), since at most three high pairs per label. Unfolded progressions ell≡N mod v[a,b] have moduli ≤sqrt(P)/L^b, coprime to N. Formula (1) applies, with α([a,b])=φ(v)/φ(v[a,b]) even if v overlaps [a,b]. Bounded coefficient estimates and at most τ(k) choices for v per modulus k justify the effective weighted error O_eff(MP/L^4) by the same divisor-weight argument as 28ecce259.

Ordinary main term for each v is li(P)/(φ(v)G_v(z_v)). The source harmonic estimates, with the effective Mertens argument of 28ecce259, give
```
 G_v(z)=C_v log z+O_eff((1+log L)^2), C_v≳_eff 1/(1+log L),
 1/(φ(v)C_v)=R_N(v),
 Σ_{v≤Y}R_N(v)=log Y+O_eff((1+log L)^3), Y≥1 (odd v).
```
Hence 1/(φ(v)G_v(z_v)) = R_N(v) H(w)/L × (1+O_eff,κ((1+log L)^3/L)) for w≤1/2−κ, and the weighted sum has the claimed error. If f is even or (f,N)>1, the exceptional term is absent, since v[a,b] is odd and coprime to N. Otherwise f, an odd primitive quadratic conductor, is squarefree. Put r=f/(f,v). Since f|v[a,b] iff r|[a,b], its exact contribution to the switched square is χ_f(N)T_f(P)Q_r/φ(v). By (2) and |T_f(P)|≤π(P), the normalized aggregate absolute contribution is bounded by
```
 ≪_eff,κ (M/L) Σ_{v≤P^(1/2−κ)} R_N(v) ∏_{p|f,p∤v}(12/p).
```
For squarefree s|f coprime to N, R_N(su)≤(2^ω(s)/s)R_N(u) by its local factors, regardless of (s,u). Thus Σ_{v≤Y:s|v}R_N(v)≪_eff 2^ω(s)L/s for Y≤P^(1/2−κ), zero when s>Y. Majorize the product by ∏_{p|f}(12/p+1_{p|v}), expand, and sum over s|f:
```
 exceptional error ≪_eff,κ M ∏_{p|f}(12/p+2/p)
                   = O_eff,κ(M 14^ω(f)/f).                 (3)
```
For any δ>0, 14^ω(f)≤C_δ f^δ with effective C_δ=∏_{p<14^(1/δ)}max(1,14/p^δ). Taking δ=1/4 and using f>L^(3/2) bounds (3) by O_eff,κ(M L^(-9/8)), absorbed by the original harmonic error. No exceptional prime is removed.

## Quantified gain, first remaining lock

The mixed coefficient inequality (2) is finite and uniform even for small z and arbitrary allowed sets. The cutoff f>L^(3/2) absorbs (3); smaller conductors are handled effectively through zero separation. Nonnegative marked reference sums and fixed positive-exponent moment moduli (all prime factors ≥P^.05 in previous finite Janossy certificates) retain their previous estimates: such moduli cannot be divisible by f≤L^b eventually effectively. The uniform cofactor rate is now the original power of log P rather than the weaker 1/log log P from deleting a prime. All fixed-mesh errors still require their own effective estimates; no overall numerical P0 computed. The local B_I<1.160 for narrow K∈[5/3,5/3+.001] from 28ecce259 remains local. A sufficient pointwise complementary-band cap is missing. Neither Ω nor global Wall II is closed.

## Verification and next action

Companion exact rational checker tests 7391 mixed coefficients/conditional moments for allowed sets formed by N=2,6,10,14,30,42,70,210, sampled odd v≤25, z≤35 and up to three marked primes: λ_1=1, coefficient size, exact square mass, mixed difference identity, conditional bound and (2). No counterexample in this grid. This supplements the algebraic proof, not a test of analytic asymptotics. Lean executable unavailable. Request independent review of the conductor split and harmonic transfer; compute actual threshold only once global gap obtained. No paid calls, reruns or main/workflow changes.
