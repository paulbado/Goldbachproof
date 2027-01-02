# Cycle 17 — dimension-two sieve in the lower-high cofactor staircase

**Status:** unconditional quantitative refinement of the cycle-16 staircase count (pen-and-paper proof conditional only on the already derived cycle-16 exponential-sum estimates; no appeal to a conjecture), not closure of Mur II; exact-double quotient only. **Source commit:** `f65832ed97dc8464a041f12b517d132868cc5bcf` (PR #121); inputs `wallii-lower-high-cofactor-staircase-20270102.md`, `wallii-exact-double-high-density-20270102.md`, `wallii-rough-triarm-20270102.md`. 

## 1. New inequality and its use

Let P be an odd prime tending to infinity, N even, P^(5/3) ≤ N ≤ P^(42/25), L=log P, m=π(P)-1. For any of the following five already-certified staircase profiles `(rho,sigma,T,t0,h,r0,u)` (cycle 16),

```
.30 .018 .70 .60 .065 .118 .20
.35 .012 .65 .56 .055 .096 .18
.40 .004 .63 .55 .044 .086 .16
.42 .002 .61 .53 .039 .078 .16
.44 .001 .59 .53 .033 .066 .13
```

let J ⊆ [1,P^rho] and each I_j an arbitrary interval contained in `(sqrt(P),P^T]`, including N-adaptive choices. Count triples `(j,q,r)` with j in J, q prime in I_j, r prime >sqrt(P) (no upper bound needed), and i=N-jqr an odd prime in [3,P]. Denote this count by H2. Then for every fixed A>0, uniformly in N,J,I_j,

```
H2 <= 16 C0 (P-2)/(sigma^2 L^2) *
       sum_{j in J,(j,N)=1} ((2Nj)/phi(2Nj))^2 / j * sum_{q in I_j prime} 1/q
       + o(P/L^A),                    C0=3000.                     (S17)
```

Compared with the first-power log denominator in cycle 16, we gain a second power of L at the expense of squared local singular factors. This is a sieve of the **true other high prime r** alongside i, not a sieve of the quotient after an arbitrary partial low divisor. Overcounting by permitting r=q or r>P does not damage the upper bound. When transferring to exact-two-distinct-simple-high witnesses, set q to the lesser high prime, r to the greater, and j to the *entire* low cofactor v. This assignment is injective on centers i and has the stated primality of r.

Since `2Nj <= 2P^2.12`, eventually and uniformly `(2Nj)/phi(2Nj) <= 4 log L`: split primes at L, bound the small product by Mertens' product theorem and the logarithm of the large-prime product by `log(2Nj)/((L-1)log L)=o(1)`. By prime Mertens, sum_q 1/q <= log(2T)+o(1)<1. Thus if δm distinct exact-double centers in one covered profile use low cofactors from J, for any fixed δ>0 and all sufficiently large P,

```
sum_{j in J} 1/j >= δ sigma^2 L / (512 C0 (log L)^2).              (H17)
```

In particular, if each j is at least P^β, then `|J| >= P^β δ sigma^2 L /(512 C0 (log L)^2)`; if instead j has all its prime factors >P^γ for any fixed γ>0 (including j=1), then

```
sum 1/j <= product_{P^γ<p<=P^rho} (1-1/p)^(-1) = O_{γ,rho}(1),
```

so those exact-double centers in the union of the covered profiles are **o(m)**, uniform in N. More generally any N-adaptive family of entire cofactors carrying harmonic mass `o(L/(log L)^2)` contributes o(m). This excludes fixed positive-density single-cofactor, bounded harmonic complexity, or fully P^γ-rough explanations inside the staircase, even if the cofactor family is selected adversarially after N is fixed.

Further consequence for a partial rough mark: fix γ>0 and factor each entire low cofactor uniquely as j=b*d with b P^γ-smooth and d having all prime factors >P^γ. The family with b<=exp(L/(log L)^3) has harmonic mass at most `(1+L/(log L)^3) * O_{γ,rho}(1)=o(L/(log L)^2)` by summing over b and multiplying the rough Euler product. Therefore, except for o(m) of the covered exact-double centers, the P^γ-smooth part of the whole low cofactor exceeds `exp(L/(log L)^3)`. This transfers the exclusion to the actual rough-part/smooth-part split, but only at this subpolynomial threshold and only with the true complementary prime.

Concrete geometry: if P^(.28)≤v≤P^(.30), then for q<r, `q^2<qr=(N-i)/v<=P^1.40`, so profile 1 covers all such exact-double witnesses. A full low cofactor v on that range having all factors >P^γ has negligible contribution. This does **not** contradict the cycle-16 rough-triarm conclusion: its rough divisor d is only a portion of the low cofactor and the remaining (N-i)/(dq) need not be prime. Nor does it establish that a positive fraction of the globally necessary exact-double witnesses must lie in the covered staircase. Example use of the inherited >.0117m witnesses with v>P^.006: either >=.00585m fall outside the union, or one profile has >=.00117m in the union, forcing (H17) with δ=.001 there. The latter is not a contradiction for genuinely harmonically thick cofactor families.

## 2. Exact roots and preservation of the cycle-16 discrepancy

Set z=P^(sigma/2). Drop i≤z and i|N, for at most `(z+log_2 N) P^{o(1)} = o(P/L^A)` triples: for each fixed i, every q,r divides N-i and gives at most one j, hence count bounded by d(N-i)^2 = P^{o(1)}. The remaining triples have gcd(j,N)=1. Both high primes q,r exceed sqrt(P)>P^sigma≥z. For each j coprime to N and each such q, sieve the integer variable r in the interval corresponding to `3<=N-jqr<=P`. This interval can be replaced by the half-open interval `( (N-P-1)/(jq), (N-3)/(jq)]`; for integer i it adds no extra centers (integer i<P+1). Length is (P-2)/(jq). It need not constrain r>sqrt(P), since we count all surviving integers for an upper bound.

For p≤z, q invertible mod p. Forbidden roots of `r(N-jqr)=0 mod p` are: just 0 when p|jN, and two distinct roots 0 and `N(jq)^(-1)` otherwise. Thus ν_j(p)=1 in the former case and 2 in the latter; p=2 is in the former (N even), so 0<ν_j(p)<p. For squarefree s≤z², roots are exactly indexed by splits s=a b, (a,b)=1, (b,jN)=1: the root has r≡0 mod a and r≡N(jq)^(-1) mod b. By CRT, it equals `r ≡ c q^(-1) mod s` with c determined solely by j,N,a,b, namely c≡0 mod a, c≡Nj^(-1) mod b. This includes c=0 (all p assigned to a). Distinct splits give distinct roots.

**Transfer audit.** The cycle-16 proof is uniform for precisely this phase even when c is not coprime to s. For clarity, for any integer c the discrepancy of this one root on the interval has floor-difference centered error with phases

```
e( k n/(j s q) - k c q^(-1)/s ),    n=N-P-1 or N-3.
```

The proof uses the trivial floor bound on q≤P^t0, then Erdős–Turán at H=P^h. For each dyadic larger q~x, the periodic coefficient `1_(q,s)=1 e(-kc q^-1/s)` has |.|≤1 and Fourier L1 norm ≤sqrt(s), independent of c. In the type I proof this remains true after fixing the small factor, by Parseval over period s; in the type II proof the bounded product of shifted coefficients has the same property, again requiring neither c invertible nor c≠0. Derivative estimates on the smooth part are therefore unchanged. In the current domain all q are automatically coprime s, though summation over intermediate factors of q is treated with the same unit indicators. Explicitly, writing F=kn/(jsx), the cycle-16 type I bound is `P^eps sqrt(s)(x^(2u) sqrt(F)+x/sqrt(F))`, and the type II bound with R=P^r0 is

```
P^eps [ x R^(-1/2)
       + x^(3/8)(kn/j)^(1/4) R^(1/4)
       + x^(11/8) s^(1/2)(kn/j)^(-1/4) R^(-1/4) ].
```

The eight exponents after summing over j≤P^rho and s≤P^sigma are the same as in cycle 16 (write a0=5/3, b0=42/25):

```
t0+rho+sigma,
T+rho+sigma-h,
sigma+(b0+h)/2+t0*(2u-.5)+rho/2,
2sigma+3T/2-a0/2+3rho/2,
T+rho+sigma-r0/2,
sigma+3T/8+(b0+h+r0)/4+3rho/4,
3sigma/2+11T/8-(a0+r0)/4+5rho/4,
T/2+rho+sigma.
```

All are ≤.998 in the five profiles; `r0<u*t0` strictly and `2u<.5`. For any fixed constant B, a factor B^ω(s) is P^{o(1)} uniformly for s≤P^sigma. Thus even after summing over all roots and multiplying by any fixed exponential divisor weight, the absolute discrepancy is `o(P/L^A)` for every fixed A. Crucially these bounds are uniform before selecting J and interval endpoints. No factor for number of adaptive families, no N-average, no replacement of mobile N by a fixed residue, and no prime distribution assumption is introduced. 

## 3. Selberg quadratic form (complete elementary diagonalization)

For a fixed j define `g(s)=prod_{p|s} ν_j(p)/p` on squarefree s with prime divisors ≤z. Put f=1/g, and f1(s)=prod_{p|s}(f(p)-1)>0. Let λ_d supported on squarefree d≤z, λ_1=1. For a surviving r, `sum_{d≤z} λ_d 1_{r belongs to every forbidden event p|d}=1`, hence its square majorizes the survivor indicator everywhere. Expanding the square summed over q,r and using §2 gives a main term

```
V_j Q(λ), V_j = (P-2)/j sum_q 1/q,
Q(λ) = sum_{d,e≤z} λ_d λ_e g([d,e])
     = sum_{s≤z} f1(s) (sum_{d≤z,s|d} λ_d g(d))^2.
```

Identity follows from `g([d,e])=g(d)g(e)f((d,e))`, and `f(w)=sum_{s|w} f1(s)`. Define `G_j=sum_{s≤z} μ²(s)/f1(s)` (squarefree convention). Set `y_s=μ(s)/(f1(s) G_j)` and invert `y_s=sum_{s|d} λ_d g(d)` by Möbius inversion. Then λ_1=∑ μ(s)y_s=1 and Q(λ)=1/G_j exactly. In particular,

```
λ_d = μ(d)f(d)/(G_j f1(d)) *
      sum_{t≤z/d, (t,d)=1} μ²(t)/f1(t).
```

So |λ_d|≤f(d)/f1(d)≤3^ω(d); the stronger standard |λ_d|≤1 is not needed. Each lcm s has at most 3^ω(s) pairs, their |λ_d λ_e|≤9^ω(s), and there are at most 2^ω(s) roots; factor 54^ω(s) is harmless by §2. Coefficients vary with N,j but the weighted absolute discrepancy sum is uniform. Summing over j yields H2 ≤∑ V_j/G_j + o(P/L^A).

## 4. Explicit uniform lower bound on G_j

Put Q=2Nj. On squarefree d coprime Q, `1/f1(d)=prod 2/(p-2) >= 2^ω(d)/d`. Set A(n)=μ²(n)2^ω(n), and B multiplicative with B(p)=0, B(p^k)=k+1 for k≥2. Then (A*B)(p^k)≥τ(p^k) for every k≥0 (equality for k=0,1; for k≥2 the B term alone suffices). Thus

```
sum_{n≤z,(n,Q)=1} τ(n)/n <= (sum_{d≤z,(d,Q)=1} A(d)/d) * C0 <= C0 G_j.
```

Here `sum_{b≥1} B(b)/b = product_p (1+sum_{k≥2}(k+1)/p^k) <= exp(8 sum_p p^-2) < e^8 <3000=C0`; local inequality follows by summing `(k+1)2^(-(k-2))` =8, and `sum_{p}p^-2 <= sum_{n≥2}n^-2<1`. Take y=floor(P^(sigma/4)), then y²≤z. The left-hand τ sum is at least `(sum_{a≤y,(a,Q)=1} 1/a)^2`. Decomposing each positive integer n≤y uniquely into its Q-smooth part and its part coprime Q gives `sum_{a≤y,(a,Q)=1}1/a >= (φ(Q)/Q) * sum_{n≤y}1/n >= (φ(Q)/Q) log(y+1) > (φ(Q)/Q) sigma L/4`. Therefore

```
G_j >= (φ(Q)/Q)^2 sigma² L²/(16 C0),
```

establishing (S17). This explicit but deliberately inefficient constant avoids any unverified sieve asymptotic or uniform singular-series truncation. No numerical constant large enough to force global closure is asserted.

## 5. Sources and remaining lock

- Cycle-16 pinned note and primary derivative estimates referenced therein: S. W. Graham & G. Kolesnik, *Van der Corput's Method of Exponential Sums*, Theorem 2.2 p.8, Lemma 2.5 p.10, Cambridge excerpt https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf ; Montgomery & Vaughan, *Multiplicative Number Theory I*, Theorem 16.3 (Erdős–Turán). Dictionary: identical q,j,s,k,n,x scales; only periodic coefficient numerator c becomes CRT-dependent, preserving boundedness and Fourier L1. No improvement in dispersion exponents claimed.
- T. Tao, *254A, Notes 4: Some sieve theory*, 21 Jan 2015, § “The Selberg sieve”, equations (29)–(36), Lemma 29, Theorem 30, https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ . Primary lecture notes checked: multiplicative local 0<g(p)<1, modulus level D=R², nonnegative sequence, finite support, Selberg upper bound main X/∑h with h=g/(1−g), plus weighted absolute residuals. Here R=z, h=1/f1, X=V_j, sequence counts integer r paired with prime q (can use pair indices), forbidden events are r(N-jqr)≡0. The complete diagonalization above checks the interface independently.
- Classical PNT/prime Mertens theorem used only in the harmonic-mass corollary, not the raw (S17). Their hypotheses involve ordinary primes and fixed exponent endpoints. Uniformity in N follows from deterministic split for Q, not a PNT in progressions at N-dependent moduli. 

**First remaining lock:** positive-density exact-double centers could have entire low cofactors carrying harmonic mass comparable to L, with nontrivial singular factors; or be outside the five profiles. Prove a restriction on the harmonic mass of the *entire* adaptive cofactor family, or a stronger reflected bilinear cancellation removing this main term. A rough *partial* divisor cannot substitute for j in (S17). The new sieve does not control triples with three high factors via a prime complementary quotient; do not mix with rough-triarm lane or Lemma Ω. Neither Lean compilation nor an infinite proof of Goldbach claimed; finite exact checker independently tests the algebra only.
