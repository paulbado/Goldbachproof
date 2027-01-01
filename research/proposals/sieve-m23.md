# Mur II — a joint upper bound for actual triples and a forced sector of exact doubles

- **Author (lane)** ChatGPT, sieve and distribution, for PI Idriss Olivier Bado
- **Date** 2027-01-01 UTC
- **Base commit** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`, PR #121 snapshot `d7fb65703b6e0fc4a531cd0e02d2d4b0b9dce5bf`
- **Task ID** issue #1, #10/#11, high-prime factorial moments and Lemma Ω
- **Status** Proposed proof for independent review. The triple bound uses established inputs in its Iwaniec version. The exact-double application assumes the inherited F profile and narrow saturation. The Pouly variant is separate and provisional. No proof of Ω, Mur II or Goldbach.
- **Assumptions** PNT and reciprocal-prime Mertens. The two-root sieve and singular-factor cancellation are proved below. For the marginal incidence input use H. Iwaniec, [On the Brun–Titchmarsh theorem](https://doi.org/10.2969/jmsj/03410095), JMSJ 34 (1982), §3 Theorem 6, coefficient confirmed in Xi–Zheng [I, Table 1](https://arxiv.org/html/2404.01003v4). The original PDF returned an iframe here, so the proof-level audit of the theorem's range is inherited from `6ef345dd`. A separate classical fallback uses Montgomery–Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 2.
- **Dependencies** The terminal two-root estimate `87ba6966` and `wallii-effective-two-root-20270101.md` motivated the local calculation. Here the unsieved integer is allowed to be a product of two large primes. Use the angular bands of `sieve-xizheng-shared-frontier-20261231.md` §2 only in the Xi variant. For the last section on exact doubles only, use the common cofactor switch `684e5e00`, `37d1b130`, `0365d942` and the conditional high-tail F profile of `sieve-factorable-joint-deficits-20261231.md` §§1–2 (`58821bd`). The switch uses ordinary maximal-residue Bombieri–Vinogradov in the prime-counting form of [Vaughan, Theorem 1](https://personal.science.psu.edu/rcv4/Bombieri.pdf). Companion `sieve-m23.py` uses Python's standard library and integer inequalities.

## Statement

Let P tend to infinity through primes, N be even, K=log_P N in [5/3,1.68]. Average over the m=π(P)−1 odd prime labels ℓ≤P. Write D for the product of the **distinct** high primes √P<q≤P dividing N−ℓ, j=ω(D), s=log_P D, v=(N−ℓ)/D, w=log_P v and t=log_P q. Thus j≤3, and s+w=K+o(1) uniformly, with s+w<K. Let b=Pr(j≥2), c=Pr(j=3). All limsup bounds below are uniform over the stated limiting K range.

| Limiting K | Triple fraction c, Iwaniec | Triple fraction c, Xi refinement |
|---|---:|---:|
| 5/3 | <.1836 | <.1820 |
| [5/3,1.6687] | <.1869 | <.1851 |
| [5/3,1.68] | <.2044 | <.2025 |

These hold for actual rows, with no saturation or condition on b. The previous Xi endpoint was .2062. The new ingredient is a two-variable upper measure on the same row's marked high prime and its full cofactor. It also holds on arbitrary selected subfamilies with the same external normalization by m.

Under the additional narrow hypotheses of §4, the fraction of **all** labels giving exact doubles, .0004≤w≤.125, t_max≤.975 and t_min>.6229, has liminf >.10117 (Iwaniec) or >.10283 (Xi). The old necessary fraction .0770 used a weaker t_min cutoff. Other simultaneous cuts appear in §4.

## Proof or derivation

### 1. One marked high prime and the full cofactor

Form the positive measure

    J = (1/m) Σ_{ℓ:j=3} Σ_{q|D} δ_(t,w).

Each triple contributes three points. On a triple, w≤K−1.5 and t+w≤K−1 since the other two primes exceed √P. On R=[.5,.68]×[0,.18], every weak limit satisfies

    dJ(t,w) ≤ 8 dt dw / [t(1−t−w)²].                              (1)

The same bound on R holds jointly if exact doubles with (t,w) in R are also counted. To see this, omit ℓ≤P^.3 and ℓ|N at cost o(1), with at most three incidences each. For fixed q,v put B=qv, M=NB and n=(N−ℓ)/B. Necessarily (B,N)=1. In both cases n is free of prime divisors ≤√P. For each (q,v,n) there is at most one label, independently of whether n is prime or the product of two primes. The allowed n lie in an interval of length ≤P/B. Sieve n(N−Bn) by all primes up to

    z=(P/B)^(1/2)/(log P)^5.

Uniformly on R, P^.07/(log P)^5≤z≤P^.25. Both n and ℓ survive. The number of excluded classes mod p is ν(p)=1 when p|M and 2 otherwise. This includes p=2 since N is even. For squarefree d extend ν multiplicatively, so the CRT remainder is at most ν(d).

Here are the sieve details. Set g(p)=ν(p)/p, h(p)=g(p)/(1−g(p)), G_M(z)=Σ_{d≤z} μ²(d)h(d), all products squarefree. In the Selberg square on d≤z choose λ_1=1 by setting y_l=Σ_{l|d}λ_d g(d)=μ(l)h(l)/G_M(z) on squarefree l≤z and inverting. Since 1/g(k)=Σ_{l|k}1/h(l), the main quadratic form Σ λ_d λ_e g([d,e]) equals Σ y_l²/h(l)=1/G_M(z). The absolute λ_d equal

    ∏_{p|d}(1+h(p)) Σ_{j≤z/d,(j,d)=1} μ²(j)h(j) / G_M(z) ≤ 1

by retaining the products of such j with the divisors of d inside G_M. Thus the count for fixed q,v is at most

    P/[B G_M(z)] + O(z²(1+log z)²),

using ν([d,e])≤τ(d)τ(e). Summing the errors gives O(P/(log P)^7)=o(m), since Σ_q 1/q=O(1) on the given band and Σ_v 1/v=O(log P).

For uniformity in M define

    C_M=∏_{p|M}(1−1/p) ∏_{p∤M}(p−1)²/[p(p−2)].

For fixed M=2, G_2(z)=(C_2/2)(log z)²+O(1+log z). Indeed convolve τ(n)/n with the multiplicative coefficients of local polynomials (1+h(p)X)(1−X/p)². All nonconstant coefficients are O(1/p²) away from 2, so their absolute logarithmic moments converge. The estimate follows from Σ_{n≤x}τ(n)/n=(log x)²/2+O(1+log x). To compare arbitrary even M, take independent Bernoulli variables for p≤z with means g(p). The probability that the product of the included primes is ≤z equals G_M(z)/∏_{p≤z}(1+h(p)). Lowering the Bernoulli means at p|M, p>2 only increases that probability. The ratio of normalizing products at M and 2 is at least C_M/C_2 because omitted factors (p−2)/(p−1) are ≤1. Hence G_M(z)/C_M≥G_2(z)/C_2 uniformly.

To cancel the remaining singular factors write L=log P and

    R_N(v)=1_{(v,N)=1}/(v C_N) ∏_{p|v}(p−1)/(p−2),

with the product taken only when (v,N)=1. Then 1_{(B,N)=1}/(B C_M)≤(1+O(P^−.5))R_N(v)/q. Uniformly for 1≤Y≤P^.18,

    Σ_{v≤Y} R_N(v)=log Y+o(L).

For a direct proof, expand v C_N R_N(v)=Σ_{d|v}a(d), with squarefree support and a(p)=−1 for p|N, a(p)=1/(p−2) otherwise. The Euler product Σ a(d)/d is C_N. The absolute mass and its first log moment divided by C_N are both bounded by a fixed power of log L. Indeed the absolute-to-signed product is ∏_{p|N}(1+1/p)/(1−1/p), bounded by splitting at L, using Mertens below L and Σ_{p|N,p>L}log p/p≤log N/L above. For the logarithmic moment, additionally sum O(log p/p) over p|N and O(log p/p²) over the other primes. Summing the divisor expansion and bounding the omitted tail using log Y≤log d for d>Y gives the claim, also for Y=1.

After division by m, the main term is thus bounded by (8+o(1))R_N(v)/[q L(1−t−w)²]. Apply reciprocal-prime Mertens to q and the preceding harmonic estimate to v, first on rectangles and then by positive approximation. This proves (1), with no boundary atoms. No uniform distribution theorem for products of large primes in progressions is involved.

### 2. Combining the joint density with an angular upper bound

For all-row high incidence on [.5,a], write C(t)dt/t for the upper measure. For a≤.576 the established Iwaniec input is C(t)=8/(6−7t). The max over reduced classes permits the moving N, and q|N contributes only ℓ=q. Sum the per-modulus bound by reciprocal-prime Mertens. The fallback C(t)=2/(1−t) follows from classical Brun–Titchmarsh. The optional Xi improvement uses [Xi–Zheng I, §6.4](https://arxiv.org/html/2404.01003v4), (6.13), (6.14), (6.17), and [II, §3.4](https://arxiv.org/html/2504.12692v2), with prime moduli and the exact seven subbands in `angular()` of the companion. Their endpoints and proof-level range guards are inherited from `9b310e0`. Outside those subbands the Iwaniec coefficient remains in force.

Take K≤H in the limit. Let a>.5, r>0, L₀=1/(3a−H+r)>0 and λ(t)=L₀(a−t)_+. Let B(w) be a bounded nonnegative piecewise continuous function equal to L₀ for w≥r. Put

    f(t,w)=1/3+B(w)((H−w)/3−t).
    F(t,w)=(f(t,w)−λ(t))_+.

On each triple Σ_{q|D} f(t,w)=1+B(w)(H−w−s)≥1−o(1). For w≥r one has f≤L₀(a−t)≤λ(t). For any 0≤d<r the limiting normalized triple fraction with w≥d therefore satisfies

    c_{≥d} ≤ L₀ ∫_.5^a (a−t) C(t) dt/t
              + ∫_d^r ∫_.5^.68 8 F(t,w) dt dw/[t(1−t−w)²].           (2)

The first summand spends the available one-prime incidence only once. The second pays the positive remainder using (1). There is no independence assumption, and the signed f is used only through its triple sum. Piecewise jumps in w cause no difficulty by (1).

### 3. Exact rational certificates

Use mesh n=5000. Each list in the table is in hundredths. Linearly interpolate the six values at w=i r/5, i=0,…,5, and freeze at the left endpoint on each w mesh cell below r. Above r use L₀.

| H | input | a | r | 100 times the six slopes |
|---|---|---:|---:|---|
| 5/3 or 1.6687 | Iwaniec or Xi | .568 | .081 | 650, 715, 770, 920, 980, 825 |
| 1.68 | Iwaniec or Xi | .576 | .080 | 600, 667, 720, 830, 915, 735 |
| 5/3 | classical BT | .562 | .096 | 650, 720, 810, 970, 1130, 890 |
| 5/3 | provisional Pouly | .572 | .071 | 665, 712, 786, 957, 980, 820 |

On each cell F decreases in w with the frozen slope. In t it is convex separately on each side of a, a mesh point. Upper-bound it by the chord of its two t values at the lower w edge. Bound the density by its upper-right value since both derivatives are positive throughout R. For a cell indexed by i=nt, j=nw at the lower-left corner, this gives

    4n [F(i/n,j/n)+F((i+1)/n,j/n)] / [(i+1)(n−i−j−2)²].

Round each cell upward to 10^−18. At t≥a, F=0 implies it stays zero at higher t on this row. For C(t)=c₀/(A−Bt), the angular integral on [l,h] equals

    c₀[(a/A)log(h/l)+(1/B−a/A)log((A−Bh)/(A−Bl))].

For x≥1, y=(x−1)/(x+1), use 2Σ_{i=0}^{19}y^(2i+1)/(2i+1) with upper remainder 2y^41/[41(1−y²)], and reciprocals for x<1. All strict comparisons in `python sieve-m23.py` are rational. At H=5/3 the Iwaniec angular and residual terms are ≤.127957894 and ≤.055613178. Classical BT alone gives c<.2102. If one grants Pouly [Hexagon 2612.06898v1](https://hexagonmath.org/2612.06898v1) Theorem 1.1 in the compact-uniform form of `sieve04-pouly-moment-audit-20270101.md` §3, then c<.1628 using C(t)=2/(2−2.5t) below .6. Exceptional prime moduli cost o(1) by BT and the power saving. This last calculation is conditional on a recent unverified analytic proof. The restricted prime-denominator estimate in #121 alone does not supply that coefficient.

### 4. Conditional consequence for actual exact doubles

Assume E s≥K−.5−o(1), limsup b≤.31 and the two inherited upper measures on the same limiting rows:

- multi-row cofactor w for w<.5, ν(dw)=2 dw/(.5−w),
- all-row high incidence on [.8948,1], Γ_K(dt)=12 dt/[t(6−K−3t)] including absence of a terminal atom.

The latter is the project's conditional F input. For u<.5 and z≥.8948, define

    M(u)=2u−2(.5−u)log(.5/(.5−u)),
    G(K,z)=12[(z/A)log z+(1/3−z/A)log((A−3z)/(A−3))], A=6−K,
    Δ(K,b)=z(1−b)+(K−u)b+M(u)+G(K,z)−(K−.5).

On a multi-row let R=(w−u)_+ + Σ_high(t−z)_+. Comparing s=K−w to K−u, and using s≤z+Σ(t−z)_+ on nonmulti rows, gives E[1_multi R]≤Δ. Indeed the positive term (u−w)_+ on multi rows costs at most M(u), and all-row upper hinge costs at most G. In particular Δ≥0. For u=.072,z=.92 the upper bound on Δ at K=1.6687, b=.31 is negative. Since ∂_bΔ=K−u−z>0 and ∂_K G≤12(1−z)²/[2z(3−1.68)²], every limiting K is in [K₀,K₁]=[5/3,1.6687).

Fix d=.0004. Remove w<d at cost ≤2log(.5/(.5−d)) for all multi rows combined. Charge triples only at w≥d. For K in [K₀,K₁] use (2) with H=K, the first line of the parameter table and every slope below r multiplied by (3a−K₀+r)/(3a−K+r). Multiplying the entire certificate by 3a−K+r makes the angular term constant and the positive part of each residual affine in K before clipping. Thus the scaled bound is convex in K. At the endpoints the verified unscaled upper bounds for c_{≥d} are approximately (.183063072,.186159744) for Iwaniec and (.181405128,.184472814) for Xi. The companion uses unrounded rational endpoints c₀,c₁. Since c₁>c₀ and the scaling factor is decreasing, the bound throughout is ≤c₀+(c₁−c₀)(K−K₀)/(K₁−K₀), by the secant inequality.

Retain exact doubles with w≥d and R<g. Their limiting fraction is at least

    b−2log(.5/(.5−d))−c₀−(c₁−c₀)(K−K₀)/(K₁−K₀)−Δ(K,b)/g.         (3)

For each row of the table below, 1−(K₀−u−z)/g<0, ∂_K G<.035 and (c₁−c₀)/(K₁−K₀)<.655/g. Hence (3) is smallest at b=.31, K=K₀. The retained rows satisfy w≤u+g, t_max≤z+g and w+t_max≤u+z+g jointly, so t_min≥K₀−u−z−g−o(1). The printed t_min thresholds are strictly smaller. One may apply the R cut directly at finite P and take liminf, since the integrated positive-part cost converges along each weakly convergent subsequence. The w=d triple boundary is null by (1) and the low-w multi boundary by ν.

| u | z | g | t_min > | w ≤ | t_max ≤ | Iwaniec fraction > | Xi fraction > |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .0687 | .9187 | .0563 | .6229 | .1250 | .9750 | .10117 | .10283 |
| .0647 | .9159 | .0460 | .6400 | .1107 | .9619 | .0923 | .0940 |
| .0628 | .9149 | .0389 | .6500 | .1017 | .9538 | .0835 | .0852 |
| .0599 | .9133 | .0334 | .6600 | .0933 | .9467 | .0702 | .0718 |
| .0571 | .9117 | .0311 | .6667 | .0882 | .9428 | .0574 | .0591 |
| .0554 | .9108 | .0304 | .6700 | .0858 | .9412 | .0498 | .0514 |
| .0523 | .9091 | .0302 | .6750 | .0825 | .9393 | .0362 | .0379 |
| .0487 | .9072 | .0306 | .6801 | .0793 | .9378 | .0200 | .0216 |
| .0472 | .9064 | .0310 | .6820 | .0782 | .9374 | .0133 | .0149 |
| .0446 | .9050 | .0320 | .6850 | .0766 | .9370 | .0021 | .0038 |

Each row assumes the same F/saturation inputs. Do not sum the fractions. Every row has the additional lower restriction w≥.0004.

## First unsupported estimate / gaps

For a general selected set A of labels put M_i(A)=Σ_{ℓ∈A} binom(j(ℓ),i). Then M₃(A)/m≤c, and M₂(A)−M₃(A) counts one per exact double and two per triple. If A excludes some of the high primes in the definition of j, the triple upper bound still follows by domination. A statement normalized by |A| costs a factor m/|A|. Neither a conditional first moment on D_η nor a lower bound for M₂(D_η) follows automatically. This respects the correction in [#10](https://github.com/paulbado/Goldbachproof/pull/10#issuecomment-7787960153) and the [#11 audit](https://github.com/paulbado/Goldbachproof/pull/11#issuecomment-7792107285).

Hughes [arXiv:2612.15815v1](https://arxiv.org/pdf/2612.15815), Theorem 3 p.2, Theorem 12 p.5 and Remark 44 pp.43–44, does not give a uniform reflected N−ah bound. Theorem 12 keeps ν fixed in ah−ν, allows the constant to depend on ν, and uses its own subpolynomial product set. The change of scale is concrete here. For any A⊂[1,(N−P)/P], if 1≤N−ah≤P, then h≥P, so each h admits at most one such integer a. At that sparse support, taking absolute values over h removes cancellation between a entirely. In particular a direct transplantation of the arbitrarily strong log-saving estimate for general A is unsupported. This does not contradict Hughes's actual statement.

## Quantitative gain (or quantified obstruction)

At K→5/3 the Iwaniec variant improves .2062 to .1836 without using the switched cofactor cap in the triple bound. Adding the inherited narrow-saturation hypotheses forces >.10117 exact doubles in the first table sector of §4, compared with >.0770 previously. The threshold t_min>.6801 puts both prime factors above the nominal P^(K−1) length across the narrow K band. This identifies a more restricted analytic target, without implying its upper bound.

## Next action

Independently check (1), the integer scaling in (2), and the inherited F input. A genuine uniform upper bound ≤.0200 for the exact-double sector .0004≤w≤.0793, .6801<t_min≤t_max≤.9378 would rule out the narrow branch under F. Broad b and the global Ω inequality need additional arguments.
