# Mur II — short-double frontier from a shared complementary-band cofactor price

**Status:** PROVED conditional necessary inequality from the existing H++, individual Brun–Titchmarsh and canonical switched-cofactor caps; not a proof of Mur II or Goldbach. **Date:** 2026-12-31. **Source main:** `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`. **Source research:** PR #121, initial head `2eb63f34a1755798657306817b83a0827441da08`; prior short-double frontier `14442d6703674cdbaf5e60ed229de2bd47a372fd`; conditional marker `85f8ebc55805f4b9f82df7ca7da02d8a339fd877`. Checker commit `a9269d6f92a741f4233757d98d8a57c94fa70d4c`. No external paid API, rerun, or main modification.

## Exact statement and scope

Along any saturated sequence P→∞, P prime, N even, K=log_P N in [5/3,1.67], take the m=π(P)−1 odd-prime labels ℓ≤P, with normalized row average E. Write D for the product of **all distinct** prime factors q in (sqrt(P),P] of N−ℓ; j=ω(D)≤3 since N<P². Write s=log_P D, v=(N−ℓ)/D≥1, w=log_P v; s≤K−w. Saturation means E s≥K−1/2−o(1). For κ>0 define Qκ={j=2, s>K−1/2+κ}, hκ=E 1_Qκ, Yκ=E[s 1_Qκ]. These are genuine short double rows, v<P^(1/2−κ).

Under the cap dependencies below the following strict lower bounds hold for the liminf of hκ and Yκ respectively, uniformly in the indicated K interval. Decimal entries are terminating rationals, independently certified with positive slack.

| κ | liminf hκ > | liminf Yκ > |
|---:|---:|---:|
| .001 | .0321 | .0521 |
| .005 | .0266 | .0432 |
| .010 | .0192 | .0313 |
| .015 | .0113 | .0184 |
| .020 | .0028 | .0046 |
| .021 | .0010 | .0017 |
| .0215 | .00015 | .00025 |

On K∈[5/3,5/3+.00005], κ=.023 gives liminf hκ>.0007 and liminf Yκ>.0012.

At κ=.001 the earlier `14442d6` Xκ=E[(s−1)1_Qκ] lower bound .0162 implied count >.02417 and mass >.04037. Direct scores give strictly stronger necessary count and mass. The result does not require the additional assumption b≤.31 used in `85f8ebc` (their marker b, not the angular parameter b below). No summation of nested κ inequalities is valid.

## Dependencies and bibliography audit

1. Individual Montgomery–Vaughan Brun–Titchmarsh, *The large sieve*, Mathematika 20 (1973), Theorem 2, equation (1.10), p.121: https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . For an interval length y>k and reduced class a mod k, prime count ≤2y/(φ(k) log(y/k)). Apply to ℓ≤P, k=q, a=N mod q, q≤P^b; labels ℓ|N may be discarded at O(log N) rows. Integration over compact t=log_P q∈[.5,b] gives unweighted angular cap U_b below (prime harmonic partial summation). Boundary contribution is negligible. No uniform BT near t=1 asserted.
2. Repository `docs/hooley-large-residue.md` §9 H++ weighted cap density 12/(5−K−2t), t∈[.8,1], with division by t for an unweighted test function. No endpoint atom: `d064488ee4a50143489b4349c3a786313fb71173` §B1. Use only existing cap, no new H++ proof.
3. Canonical full-high switch: `684e5e00edcd5842667636b36d8ff0427ee56bad` finite square, `37d1b130aa6e6f94457ca700e03f39eeddb01f36` harmonic cumulative integration, `28ecce259973b9a4a4fc04b7a94e72c1d3f50287` effective switch repair. For fixed bounded nonnegative continuous G supported on 0≤w<.08,
   E[1_{j≥2} G(w)] ≤ ∫_0^.08 G(w) 2/(.5−w) dw + o(1).
   This is ordinary Bombieri–Vinogradov below its modulus threshold after switching and integrating over the cofactor; the full canonical D matters. See Vaughan, *The Bombieri–Vinogradov theorem*, §1 equations (1)–(4), https://personal.science.psu.edu/rcv4/Bombieri.pdf . The modulus in the finite square is v[d1,d2], not [v,d1,d2]. The support .08 is strictly below the BV gap. No reflected moving-target theorem is assumed. We use asymptotic caps, not an effective global N₀; effective switch alone does not supply effectivity of every dependency.

## New row-level certificate

Partition K∈[L,H] into finitely many rational cells. Fix .5<b<z<1, z≥.8, 0<μ<1, setting s₀=H−.5+κ, z<s₀<2b, 3b>H, β=(s₀−z)/(2b−s₀)>0.
For each row let
- A_b=Σ_{q|D}(b−log_P q)_+,
- T_z=Σ_{q|D}(log_P q−z)_+,
- X=1_{j=2,s>s₀} in the count certificate, or s 1_{j=2,s>s₀} in the mass certificate.

The two common incidence caps are
U_b=2[b log(2b)+(1−b)log(2(1−b))], E A_b≤U_b+o(1);
H_H(z)=∫_z^1 (t−z)12/[t(5−H−2t)]dt, E T_z≤H_H(z)+o(1).
The second follows from monotonicity in K; both count all rows, not disjoint subsets.

Define the affine lines g₃(w)=(1+β)(H−w)−z−3βb, and
g₂(w)=H−w−z−μ for count, or g₂(w)=(1−μ)(H−w)−z for mass.
Set G(w)=max(0,g₃(w),g₂(w)). Then pointwise
```
s ≤ z + β A_b + T_z + μ X + 1_{j≥2}G(w).
```
Proof by j:
- j=0: s=0.
- j=1: s≤z+T_z.
- j=2, s≤s₀: A_b≥2b−s, hence z+β A_b≥s by β's defining equality at s₀.
- j=3: A_b≥3b−s, thus s−z−β A_b−T_z≤(1+β)s−z−3βb≤g₃(w).
- j=2, s>s₀: drop the two nonnegative angular and tail terms. In the count case the residual is at most s−z−μ≤g₂(w). In the mass case, (1−μ)s−z≤g₂(w) since μ<1.

The novelty within this branch is using **one common short-cofactor envelope** for two mutually exclusive row types, i.e. max rather than adding separate switched-cofactor expenses. This simultaneously monetizes complementary short bands for triple rows and deep double rows. The canonical quotient v is unique per row. Parameters used below certify support of G strictly below .08, so no unsupported long-cofactor bound is invoked.

Averaging, applying the common caps and saturation gives
```
E X ≥ [L−.5−z−β U_b−H_H(z)−∫ G(w) 2/(.5−w) dw]/μ − o(1).
```
Since s₀≥K−.5+κ, X is dominated by the required count or mass score. No independence or probabilistic hypothesis. The finite parameter cells preserve the uniform o(1).

## Exact constants and numerical counterexample checks

File: `research/proposals/sieve-shared-cofactor-frontier-20261231.py`.
500 rational cells over [5/3,1.67], 7 values of κ × 2 scores, plus two narrow-end certificates; 7002 certificates passed. The exact machinery is rational arithmetic with rigorous logarithm brackets, not a floating point LP. Let C=5−H. Then
H_H(z)=12[(z/C)log z + (1−2z/C)/2 log((C−2z)/(C−2))].
Partition positive G at the rational roots and crossover of its two affine lines. On any interval [x,y] where G=a−dw,
∫_x^y 2G(w)/(.5−w)dw=2[d(y−x)+(a−d/2)log((.5−x)/(.5−y))].
For rational x≥1, t=(x−1)/(x+1), log x lies between 2Σ_{n=0}^{11} t^(2n+1)/(2n+1) and that sum plus 2t^25/[25(1−t²)]. Invert for x<1 and choose bracket endpoints by coefficient signs. All parameters and cell minima are reproducible. Approximate decimal minima (display only) for h and Y respectively are .0321964122/.0522000760, .0267094131/.0433536760, .0193198015/.0314053402, .0113663244/.0185046728, .0028717586/.0046826685, .0011096072/.0018099000, .0002207375/.0003601072. Narrow-end .0008934644/.0014554220. Thus every table constant has certified positive slack.
322,910 finite actual row inequalities tested at P=101,503,1009,2003, with floating log tolerance 1e−11. No counterexample. These test pointwise algebra only, not the analytic asymptotics or Goldbach and not a proof substitute. Lean executable unavailable.

## First remaining lock / no closure

A competing **upper** bound on the very same short-double population is still needed, ideally a joint cap for angular bands and cofactor intervals, not another separate marginal. In particular the count and mass inequalities are both necessary, and the present certificates do not tie the prime-denominator moments sufficiently to exclude them. No claim of complete Mur II, no proof of Lemma Ω and no certification of any model agreement. Prior failed marginal combination not reused without new common-cofactor estimate. The remaining analytic bridge is not supplied by reciprocity or this proof's finite computations.
