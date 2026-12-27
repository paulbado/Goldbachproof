# Wall II / fixed multiplier: power-saving positive transfer through a root mesh

- Author (lane): ChatGPT for PI Idriss Olivier Bado.
- Date: 2026-12-27.
- Base commit: `91b442e804de02a89b178d8f3ebbb9828e9f0cd6` (PR #139; main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`).
- Task ID: Wall II / double-side root mesh, 2026-12-27-1307.
- Status: proposed unconditional analytical transfer lemma; independent review pending. No proof of pointwise positivity or Lemma Ω. No use of RH, EH, or an assumed prime-tuple asymptotic.
- Assumptions: fixed odd prime m, even X<=N<2X, m not|N, and 3|N or m!=2 mod 3; X sufficiently large in terms of m. Same label window as PR #139. No uniformity for growing m or an effective numerical X_0.
- Dependencies: local density computation of PR #139, Bombieri–Vinogradov for the prime-label population upper bound, dimension 1/2/3 DHR upper sieve (Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, CUP 2008, Theorem 9.1; see Franze–Kao, JNT 210 (2020), eq. (19), https://arxiv.org/pdf/1812.11280#page=5), Mertens for primes. The complementary-divisor idea for a single side is related to PR #138; the fixed-multiplier two-side mesh, growing exponent, and compression below are separate from its full-composite transfer (the latest #138 head is fe114862fbc3d8183916f997e852a2b7761a4f87). We do not inherit any unproved signed estimate from #138.

## Statement

Use L=log X, H=floor(X/L^3), z=(2X)^(1/17). Prime labels ell in (H/2,H] with ell=N mod m give q=(N-ell)/m and r=N-q. Let F be the full family with q and r z-rough (all prime factors >=z). Let E_z be its subfamily with ell*q*r squarefree. Both contain every successful prime pair when X is large. Let G count these successes; in particular G>0 suffices for Goldbach at this N, but G need not count all possible representations.

Use M and V=V_N(z) as in PR #139:

    M=(li(H)-li(H/2))/phi(m);
    g(p)=2/m if p=m;
         0 if p!=m and p|N;
         1/(p-1) if p!=m, p not|N and p|(m-1);
         2/(p-1) otherwise;
    V=prod_{p<z}(1-g(p)).

Define the fixed endpoints for side n=q or r:

    a_q=(N-H)/m,     b_q=(N-H/2)/m;
    a_r=N-b_q,       b_r=N-a_q.
    J=ceil(X^(2/5)), R=ceil(L/(16 log L)),
    D_{n,k}=sqrt(a_n+(b_n-a_n) k/J), k=0,...,J.

Here the side index n means q or r, not the variable integer itself: all thresholds depend only on N,m,X and the chosen side, not on ell.

For real D>1 define
    U_D(v)=sum_{d|v,d<=D} mu(d),
    W_D(v)=sum_{d|v,d<=D} mu(d) log(D/d)/log D.
Put B=2^17 and let
    b(u)=1-prod_{j=1}^B (1-u^2/j^2).
For integers |u|<=B this is exactly 1_{u!=0}. Define the positive score
    F_n(v) = W_{D_{n,0}}(v)^(2R) * prod_{k=0}^J b(U_{D_{n,k}}(v)).
For either family T=F or E_z set S_T=sum_{ell in T} F_q(q)F_r(r).

Then uniformly over admissible N, for sufficiently large X,

    0 <= S_{E_z}-G <<_m M V X^(-3/8),
    0 <= S_F-G     <<_m M V X^(-1/20).              (1)

The slightly stronger asymptotic exponents from the proof are -2/5+o(1) and -1/17+o(1), respectively. The score is not a primality test invoked on q,r; it consists of fixed-threshold signed divisor sums and a Boolean polynomial. Its positivity is not presently bounded from below.

There is a divisor-coefficient compression with NO exponential dependence on the number J of cutoffs. On any squarefree z-rough a<=2X set
    lambda_n(a)=sum_{d|a} mu(a/d) F_n(d).
For v in the squarefree rough family,
    F_n(v)=sum_{a|v} lambda_n(a),
    |lambda_n(a)| <= (1+2^(2R))^omega(a) = X^o(1)     (2)
uniformly. Also lambda_n(a)=mu(a) for squarefree a<=D_{n,0}, and lambda_n(p)=0 for primes p>D_{n,J}. Thus the large mesh does not by itself explode the divisor coefficients. It does not reduce their modulus support to the BV range.

## Proof or derivation

### 1. Population and uniform local upper factors

All sides are between c_m X and 2X, so a z-rough side has Omega<=17, and so does any divisor of it. For squarefree or nonsquarefree such v, |U_D(v)|<=2^omega(v)<=B and |W_D(v)|<=2^omega(v)<=B, because each individual log weight lies in [0,1]. Therefore the polynomial b really is a Boolean gate, and 0<=F_n(v)<=2^(34R)=X^o(1). Prime sides are >D_{n,J}, hence their scores are 1.

The upper bound |F| <<_m M V follows from the prime-label dimension-two sieve as in PR #139, with no forced primes. For completeness: for squarefree s supported on p<z, CRT counts prime labels with s|qr using at most 2^omega(s) reduced residue classes mod ms, with the local densities g above (the prime m uses the m lifts mod m^2). Use sieve level X^(.30). Weighted BV covers the DHR remainder sum with 4^omega(s) because the resulting CRT coefficients are bounded by 8^omega(s); Cauchy–Schwarz, Brun–Titchmarsh, and the Euler bound sum_{u<=H}64^omega(u)/phi(u) << (log H)^64 supply arbitrary log savings (details in base note). The DHR upper function is finite at s=5.1. The dimension bound is uniform by g(p)<=2/(p-1) outside the finitely many small primes, and Mertens, as in the base note; in particular V >>_m L^-2. No lower estimate on |F| or on G is used.

### 2. Complementary divisors give exact parity-sensitive zeros

For squarefree composite v with k=omega(v), at x=sqrt(v) no integer divisor equals x, and d -> v/d sends mu(d) to (-1)^k mu(d).
- If k is even, U_x(v)=0, as the two halves of the total divisor sum are equal and their sum is 0.
- If k is odd (necessarily k>=3), sum_{d|v} mu(d) (log x-log d)=0, since sum mu(d)=sum mu(d)log d=0 for a squarefree integer with at least two prime factors. Complementary terms coincide, so the half-sum is zero: J_x(v)=0 for J_x=log(x) W_x.

For odd k, each function [t-log d]_+ is 1-Lipschitz in t, including at the cutoff. Since a_n<=v<=b_n, log(sqrt(v)/D_{n,0})<= (1/2)log(b_n/a_n)=O_m(H/X). It follows that
    |W_{D_{n,0}}(v)| <= C_m 2^17 H/(X L) = O_m(L^-4).
For such a composite the score bound after raising to power 2R is X^(-1/2+o(1)): indeed 2R*( -4 log L+O_m(1))=-(1/2)L+o(L). Even multiplying by the other side score 2^(34R)=X^o(1), its contribution is at most X^(-1/2+o(1)) per row. By section 1 the total odd-composite mass is <<_m M V X^(-1/2+o(1)).

### 3. Even survivors must have a near-equal factorization

For even k>=2 and squarefree v, let d be the largest divisor below sqrt(v), e=v/d the least divisor above it. The exact zero U_x(v)=0 persists for any real x in [d,e). If all mesh gates equal 1, there cannot be a mesh point in that gap, in particular the last mesh point at or below sqrt(v) lies strictly below d. (If sqrt(v) itself is a mesh point, its gate is zero.) Consequently
    0 < v-d^2 <= (b_n-a_n)/J,
    0 < e-d = (v-d^2)/d <<_m H/(sqrt(X) J).
Also both d and e are within O_m(H/sqrt(X)) of sqrt(a_n) and are z-rough. This is deterministic; it uses a mesh in squared-cutoff coordinates, not a random shift. Put Y=H/sqrt(X), J~X^.4; thus d lies in an interval of length O_m(Y), and for fixed d the e interval has length O_m(Y/J)~X^.1/L^3.

### 4. Three-linear-form upper bound for the small factor gap

We count such pairs (d,e) subject to ell prime and the other side rough. We may discard the restriction that every d must be a particular largest divisor, since the following is an upper bound.

First the number of z-rough d in an interval of length O_m(Y) is <<_m Y/L by the dimension-one upper sieve with local density 1/p. Next fix such a d. For q=de the three forms in e are
    e, N-de, N-mde.
For r=de the three forms are
    e, N-de, mde-(m-1)N.
In either case e and the other side are z-rough, and the last form is a prime ell>H/2>z. Hence all three forms avoid zero at all p<z. Since d is z-rough it is a unit mod every such p. The number nu_N(p) of forbidden residues in e for either system is exactly

    2 if p=m,
    1 if p!=m, p|N,
    2 if p!=m, p not|N, p|(m-1),
    3 otherwise.

In particular nu_N(2)=1 and nu_N(3)<3 by admissibility. Outside p=m the equality
    1-nu_N(p)/p = (1-1/p)(1-g(p))
holds; at p=m the ratio of the left side to the right side equals (1-1/m)^(-1). Therefore the three-form local product is exactly
    prod_{p<z}(1-nu_N(p)/p)
      = (1-1/m)^(-1) V prod_{p<z}(1-1/p)
      = (1+o(1)) (1-1/m)^(-1) e^(-gamma) V/log z
for large X. This is why the upper estimate keeps the full moving-N singular factor rather than introducing an uncontrolled uniform constant. For all p>=5, nu<=3, so the dimension-three condition follows uniformly from Mertens and (1-3/p)^(-1)/(1-1/p)^(-3)=1+O(1/p^2); finite exceptional primes are harmless.

Use DHR **upper** sieve at level D_s=X^(3/40)=X^.075 on intervals of length O_m(Y/J), with z=(2X)^(1/17). Its upper parameter log D_s/log z -> 51/40=1.275 (we do not use positivity of the lower function). For squarefree s supported on p<z the exact interval discrepancy is O(nu_N(s)) by CRT, so the weighted remainder is
    O(sum_{s<=D_s} 12^omega(s)) = O(D_s (log(2D_s))^11)
by 12^omega(s)<=tau_12(s) and elementary divisor summation. This is o((Y/J) V/L) because Y/J~X^.1/L^3, V>>L^-2 and .075<.1. Multiplicative dimension constants and F_3(51/40) are fixed, independent of d and N. The same level with dimension one gives the earlier bound for d. Thus for each fixed d there are <<_m (Y/J) V/L possible e, and in total per side
    #even-surviving rows <<_m Y^2 V/(J L^2)
                         <<_m M V H/(J X L)
                         = M V X^(-2/5+o(1)).
No extra primality assumptions on d or e are made. Multiplication by both score bounds contributes only 2^(68R)=X^o(1). This proves (1) for E_z after also considering odd composite rows.

### 5. Nonsquarefree rows in the full rough family

If a prime square p^2 divides q or r in F, then p>=z and raw congruence counting in the side interval gives O_m(H/z+sqrt(X)) such rows. In fact sum_{p>=z,p<=sqrt(2X)}(O_m(H/p^2)+1) has this bound. If gcd(q,r)>1, a prime p>=z divides N, and there are at most 17 such primes; their raw count is O_m(H/z+1). Finally ell cannot divide q or r: the quotient would be >1 but O_m(L^3)<z, contradicting roughness. Hence |F minus E_z| <<_m H/z+sqrt(X). The score on these rows is bounded by 2^(68R)=X^o(1), and M V >>_m H/L^3, so their total is <<_m M V X^(-1/17+o(1)). Every prime pair has distinct prime entries ell,q,r for large X since m>=3, ell=o(X) and (r-q)~_m X; it belongs to E_z. Positivity of all scores establishes the one-sided inequalities for both families.

### 6. Compression; why there is still a large-modulus barrier

Möbius inversion on squarefree divisors gives (2). For every divisor d of a squarefree rough a<=2X, F_n(d) is either zero or |W|^(2R) <= 2^(2R omega(d)). Therefore the coefficient bound is the product (1+2^(2R))^omega(a), independent of J (not merely a bound on each of the J individual factors). In particular log of that bound is O(R)=o(L). For a<=D_{n,0}, F_n(d)=0 for d>1 dividing a, since then all divisors are included so U=0. Also F_n(1)=1. Thus lambda_n(a)=mu(a). For p>D_{n,J}, F_n(p)=F_n(1)=1, giving zero prime coefficient. These identities do not eliminate large squarefree composite moduli. Implementation can avoid evaluating all J gates by listing the finitely many divisor thresholds at which U changes, then checking which zero intervals contain a mesh point; the count of possible intervals is at most 2^17.

On E_z, a|q, b|r require gcd(a,b)=gcd(ab,N)=1. Also (ab,m)=1 as all their prime factors exceed z>m. Their label constraints are exactly ell=N mod a and ell=(1-m)N mod b, plus ell=N mod m, so define A_{a,b} as the count of E_z labels in that single reduced class mod mab. The exact identity is
    S_{E_z} = sum_{a<=b_q,b<=b_r} lambda_q(a) lambda_r(b) A_{a,b}.
Only rough squarefree coprime moduli as above contribute. No assertion that A_{a,b} has a PNT-type main term uniformly to ab~X^2 follows; E_z also carries the joint roughness screen.

## First unsupported estimate / gaps

It now suffices, on this fixed-multiplier branch, to prove a lower bound for the nonnegative joint score S_{E_z} >= c M V X^(-eta) with some fixed c>0 and eta<3/8, uniformly over admissible N for sufficiently large X. Alternatively the same bound on S_F with eta<1/20 suffices, without squarefree/coprime screening. These are power-decaying targets relative to the natural local scale, rather than the full asymptotic prime-pair main term. Neither bound is established here; an all-height positive lower bound remains the central difficulty. The fine mesh essentially enforces primality through divisor cancellation, and the coefficient compression does not extend Bombieri–Vinogradov to high composite modulus products. A nonnegative score alone supplies no lower bound. There is no transfer yet to the original Williamson large-q strip in Lemma Ω. We do not claim effective constants, a practical computational speedup, or a proof of Goldbach.

## Quantitative gain (or quantified obstruction)

The earlier four-mark result ruled out treating the raw pair/triple Bonferroni errors as little-o of the natural scale. Here a different positive divisor score has a provable POWER-saving false-positive mass. The two decisive exponent choices are .4 for the mesh and .075 for the upper-sieve modulus, leaving .025 of exponent slack in the thin e-interval; for odd composite rows the complementary logarithmic zero plus 2R powers give exponent -.5+o(1). Removing nonsquarefree/coprime screening costs exponent -1/17+o(1). The main product scales with V_N(z) throughout. The exact compressed lambda bound is subpower even though J grows as X^.4; it does not imply cancellation of the large-modulus terms.

## Reproducibility

The accompanying script tests the local three-form root counts by direct enumeration, the complementary identities, exact integer comparisons with the squared mesh, nested-grid survival, prime scores, and finite Möbius compression. Output: 17,794 exact local root checks; 74,531 rough rows (54,480 squarefree-product rows), 3,552 prime pairs and 2,000 compressed identities verified. Even squarefree side survivors for meshes J=1,2,4,8,16,32 were 47,14,0,0,0,0. With R=1, total failed-pair scores were 118.7524455, 113.4165640, 111.5711453 thereafter. The diagnostic includes deliberately wider H=N/10 windows to expose mesh crossings; X=N varies by row; the finite checks do not certify the asymptotic power bounds. No Lean executable is available.

## Next action

Attack a uniform lower bound for the compressed joint score by separating the accessible CRT products from their high composite tails; do not identify subpower coefficients with subpower total discrepancy. No paid API rerun. The main bounded workflow still shows run 52065671641 (27 Dec 05:56 UTC, completed success at 06:03 UTC); no new scheduled run visible during this audit. No anomaly or new budget evidence was observed; previous scheduled run not rerun. No main changes, no external paid API calls.
