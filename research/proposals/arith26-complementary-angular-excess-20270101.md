# Mur II — forced angular **excess** of one-small-factor low pairs, with layer-cake compensation

- Author/lane: ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado, 1 Jan 2027 02 UTC.
- Sources: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 source head 44fd2cf462fe6263d1836726d7ecbc0e666fcb2a; sprint head 86cdedd9f32c652562981786bc91b06c4fbd649c; issue #1 through 8268868213, Claude PRs #174/#175 predate these new arguments. Parents 58821bd7447dd4485e1631a2b5163cb5086c272e (joint six-defect interface), d4c229ede84b18bdc65b4dd8749ada171ba3ac68 (low-pair square statistic), previous hinge commits 5a2bb66c, 28654ee0 (different cuts; not repeated here).
- Status: **conditional necessary uniform pointwise angular surplus**, with unconditional ordinary-height means. No proof of Proposition F, Mur II, Lemma Ω or Goldbach. No new AP input beyond ordinary BV at product <=sqrt(P). The pointwise **upper** on a mixed angular sector is now the target; no implication from an ordinary mean to a uniform bound.
- Source details: ordinary maximal-residue BV from R. C. Vaughan, [The Bombieri-Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf) Theorem 1 and (1)-(4), reopened in this cycle, plus BT to approach exponent .5 and weighted Mertens/PNT (reference R. C. Vaughan, [Math 571 Ch. 1](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf), Theorem 19; no confusion of this theorem with BV). For short ordinary height means only one may reuse Guth–Maynard 2405.20552v2 Cor.1.4 and §13.2 as audited and proved by reversal in arith24; no AP extension. Layer cake used below is just Fubini for a nonnegative indicator; all needed measure inequalities derived directly. No paid call or rerun, no main/workflow edit, Lean/lake unavailable.

## 1. Setup and new exact target

Same as arith24: P prime tending to infinity, N even, K=log_P N, m=pi(P)-1, uniform average over odd prime labels ell<=P. In a row n=N−ell, j counts distinct high prime factors sqrt(P)<q<=P, s their exponent sum log_P q, w=log_P(n/product high), and x_i=log_P p_i for distinct low primes p_i<=sqrt(P) dividing n. Let L0=sum x_i; 0<=L0<=w, and s+w=K+o(1) uniformly. Under inherited narrow saturation (Es>=K−.5−o(1), limsup b<=.31 with b=Pr(j>=2), conditional F and the other hypotheses in 58821bd), K0=5/3<=K<=K1=1.6687, .308<b<=.31, E(w−L0)=o(1) from unconditional E L0=.5+o(1). All statements below at every limiting point of such sequences; strict decimal margins then hold uniformly asymptotically.

For 0<c<=.25 define three nonnegative weighted statistics:

    X=E sum_{i<k,x_i+x_k>.5} x_i x_k,
    V(c)=E sum_{i<k,x_i+x_k>.5,min(x_i,x_k)<=c} x_i x_k,
    C_c=E sum_{i<k,x_i+x_k>.5} x_i x_k[1_{x_i>c}+1_{x_k>c}].

Then **2X−C_c=V(c)** because no crossing pair can have both endpoints <=c. The complementary pair mass U(c)=X−V(c) is the weighted mass of crossing pairs with both exponents >c. In particular, V(c) uses only squarefree moduli sqrt(P)<pr<=P^(.5+c), with smaller prime <=P^c, larger prime >P^(.5−c). This reaches dramatically smaller moduli than the earlier X target.

**Claim (conditional on inherited hypotheses):** the following strict lower bounds on liminf V(c) hold on every narrowly saturating sequence:

| c | d used in proof | lower V(c) | ordinary mean c²/2 | forced excess at least | maximum modulus |
|---:|---:|---:|---:|---:|---:|
| .057 | .0726 | .0017180 | .0016245 | 5.75% | P^.557 |
| .060 | .0721 | .0022408 | .0018 | 24.48% | P^.560 |
| .065 | .0713 | .0031155 | .0021125 | 47.47% | P^.565 |
| .080 | .0688 | .0057647 | .0032 | 80.14% | P^.580 |
| .100 | .0655 | .0093550 | .005 | 87.10% | P^.600 |
| .150 | .0572 | .0186215 | .01125 | 65.52% | P^.650 |
| .200 | .0489 | .0283017 | .02 | 41.50% | P^.700 |
| .250 | .0407 | .0383947 | .03125 | 22.86% | P^.750 |

Thus unlike previous total X and hinge *deficits*, at least one complementary angular family must have a substantial *surplus*. For c=.25 the other angular triangle U(.25) is <.01072 (using X<.04911), versus its ordinary mean .03125, a loss >65.69%. No independence hypothesis or free-model calculation enters.

## 2. Exact angular algebra and BV subtraction

Put M_c=sum_{x_i>c} x_i, so 0<=M_c<=L0<=w. Then E M_c=.5−c+o(1) from first marginal. The total marked pair weight incident on all low p is E[L0 M_c], except diagonals. Ordinary maximal-residue BV uniformly at moduli pr<=P^(1/2−eta), partial summation and weighted prime Mertens give

    E sum_{x_i>c} x_i² -> ∫_c^.5 t dt,
    E sum_{x_i>c, k!=i, x_i+x_k<=.5} x_i x_k -> ∫_c^.5 (.5−t) dt.

Here the marked summation is ordered: pairs with both marked appear twice, matching C_c. For the η-thin strip adjacent to the BV boundary BT supplies a bounded factor times O(η) reciprocal weighted mass; let η↓0 afterwards. Omitting p|N costs o(1) exactly as arith24 §2 (split prime divisors at (log P)^2), and prime diagonal squared reciprocal mass vanishes. Add the two displayed means to get .5(.5−c). Under saturation replacing L0 with w costs at most K E(w−L0)=o(1). Consequently

    C_c = E[(w−.5)M_c]+o(1),
    V(c)=E w²−.25−E[(w−.5)M_c]+o(1),               (1)

using E L0²=.25+2X+o(1) from arith24. Equivalently V(c)=E[(w−.5)S_c]+o(1), S_c=L0−M_c, whose first and second moments c and 1.5c² are fixed by BV for c<=.25; we do NOT assume its fuller law is known. Finite boundary atoms at fixed c vanish in the weighted first marginal. Formula (1) is conditional only through replacing L0 by w and using saturation, not through the BV terms.

## 3. Compensation of the same defects

Fix z=.92,u=.072,h=.5 and write a=K−z,D=1−z=.08. Let τ_s be singleton high incidence on [z,1], Γ_K(t)=12/[t(6−K−3t)], μ multi residual measure, ν(dw)=2dw/(h−w) on [0,u]. Inherited domination τ_s<=Γ_Kdt holds conditionally on F, with no atoms there. Nonnegative missing singleton measure ℳ=Γ_Kdt−τ_s satisfies Hdef:=∫(t−z)dℳ=D_cap+D_H. Write Ldef=D_low+D_zero. The six defects share one budget <=Δ_F(K,b)<.001333.

Arith24 §3 gave exact square baseline

    B(K,b)=(1−b)a²+b u²−I_m−I_s,
    I_m=∫_0^u (u²−w²)ν(dw),
    I_s=∫_z^1 (t−z)(2a−(t−z))Γ_K(t)dt.

Multi square corrections are nonnegative by cofactor domination for w<=u. Singleton missing high square correction is ∫(t−z)(2a−(t−z))dℳ >=(2a−D)Hdef. Lower-singleton (s<z) square correction on each row is (w−a)(w+a); on zero rows the same identity uses w=K and w−a=z. On either class, (w−a)_+ M_c<=(w−a)w, so subtraction from the square correction leaves >=a(w−a). No other row has w>a, and E[(w−a)_+]=Ldef. Thus

    E w²−E[(w−a)_+M_c] >= B+(2a−D)Hdef+a Ldef.              (2)

This cancels actual rowwise terms, not a second expenditure of Δ. Combining (1),(2), with m_c=h−c the limit of E M_c,

    V(c) >= B−h²−(a−h)m_c +(2a−D)Hdef+aLdef + E[(a−w)_+ M_c].   (3)

Dropping the last three nonnegative terms already gives V(.2)>.0210026 versus ordinary .02, max modulus P^.7. Retaining the full high-tail capacity improves the exponent to .557.

## 4. Integrated capacitary mark loading

For 0<=v<D the event w>=a−v excludes multis because w<=K−1=a−D there. It consists precisely of zeros and singletons s<=z+v. Since w=a+(w−a)_+−(a−w)_+ we have **exact weighted cofactor mass**

    E[w 1_{w>=a−v}]
       = a(1−b−τ_s((z+v,1]))+Ldef −∫_[z,z+v](t−z)dτ_s(t).     (4)

The zero-row deviation z is included. Since M_c<=w, (4) upper bounds marked mass on this event. Substitute τ_s=Γ_Kdt−ℳ and rearrange:

    E[M_c 1_{w<a−v}]
       >= m_c −a(1−b−∫_(z+v)^1 Γ_K) +∫_z^(z+v)(t−z)Γ_K(t)dt
          −aℳ((z+v,1])−Ldef−∫_[z,z+v](t−z)dℳ(t).

Integrate 0<=v<=d for fixed d<=D. Left side <=E[(a−w)_+ M_c] by layer cake (the endpoint v=D is immaterial). Tonelli gives integrated penalty from both ℳ terms exactly

    ∫_[z,1] [a min(d,t−z)+(t−z)(d−(t−z))_+] dℳ(t) <=(a+d)Hdef.

Ldef penalty is d Ldef. These are fully absorbed by actual square corrections in (3) because 2a−D>=a+d and a>=d (strict in parameter rectangle). Therefore for every c in (0,.25], d in [0,D], with **no full-Δ subtraction**,

    V(c) >= B(K,b)−h²−(a−h)(h−c)+J_{c,d}(K,b),              (5)
    J_{c,d}=d(h−c−a(1−b)) + ∫_0^D F_{a,d}(v)Γ_K(z+v)dv,
    F_{a,d}(v)=a min(d,v)+v(d−v)_+.

For v<=d the weight is v(a+d−v), otherwise ad, nonnegative and continuous. The extra v(d−v)_+ comes from retaining the exact subtracted lower-high first moment in (4); essential for the .057 margin. No atom-free w assumption beyond inherited high-incidence domination needed: all bounded limiting mark and cofactor measures work, or integrate the piecewise linear gain first. Finite o(1) log errors vanish, strict margins persist.

## 5. Uniform parameters and numerical margins

For fixed c,d, RHS(5) decreases in b: derivative u²−a²+ad<0. It increases in K: arith24 gives ∂_K B>=2(K0−z)(1−.31)−.091; derivative of −(a−h)(h−c)>=−h and that of −ad(1−b)>=−D. Integral derivative nonnegative because a and Γ_K increase in K. Sum >.358. Thus evaluate at K0,b=.31, not mixed endpoints. Exact rational atanh log enclosures (arith24 primitives I_m,I_s) give B0>.3450026. Checker partitions [0,d] and [d,D] into 2000 cells separately; Γ_K0(z+v) increasing, each cell lower bounded by exact polynomial integral of F times left Γ, rounded DOWN at scale 10^15. Strict margins in table verified; no optimality of chosen rational d asserted.

Ordinary mean V(c)=c²/2 follows by weighted Mertens on the unordered triangle min<=c and sum>.5: integrate ∫_0^c x dx. Arith24 §4 ordinary label reversal applies verbatim: row statistic bounded by K²/2; eligible moduli <=P^(.5+c)<=P^.75; odd-integer average of each modulus is 1/pr+O(1/P), total normalized rounding error O(pi(sqrt P)^2/P)=o(1). Guth–Maynard Cor.1.4 (ordinary short primes, already audited in arith24) gives every even-height interval H>=P^(2/15+eps) in fixed project band. No moving-residue inference. Long ordinary blocks use only CRT and Mertens.

Prior harmonic01 double large sieve (db1ed4727cf730967cf488c5ba75da927ed02bed) also applies with Q=P^(.5+c), singleton coefficient B_p=O(t_p) unchanged. Its bounds (3)–(5) give O(H log²P/P+P^(2c) log P) excessive heights for a fixed positive margin. On polynomial-step progressions, in contrast to a lower-tail anomaly, deleting gcd(d,h_step)>1 needs actual deleted-mass control: <=K EΣ_{p|h_step,p<=sqrt(P),p|N−ell} t_p=o_A(1) uniformly for h_step<=P^A, by BV/BT singleton marginal and Σ_{p|h_step} t_p/p=o_A(1) (split at (log P)^2, polynomial product constraint). Thus upper anomaly preserved under deletion, transformed reduced fractions retain separation. Counts not pointwise exclusion. The new complementary sign and integrated compensation (5), not a repeat of double-LS, are main result.

## 6. Verification and first remaining lock

`arith26-complementary-angular-excess-20270101.py` executed: exact B,Δ, derivative margins and reference integral cell lower sums; 12515 rational synthetic angular row identities, 1800 arbitrary synthetic rational measures for integrated compensation (finite reference missing measure, multi square exact), 52569 genuine finite prime row/cutoff checks using exact prime-power inequalities and integer proxy pair weights. All passed. Tests do not verify F, saturation, prime asymptotics or infinite conclusion. Lean/lake unavailable. No paid calls, reruns or main edits.

First unsupported estimate: genuine pointwise **upper** V(.057)<=.0017180 or V(.1)<=.0093550 (much larger relative slack) uniformly in narrow K-band, or show all excesses incompatible with other same-height cuts. Now a mixed angular problem with one short factor and level .557 or .6, not previous total-low-pair lower bound at .77. Ordinary means and sparse exceptional counts insufficient. Conditional F and broad b>.31 remain separate dependencies; no global cost change, no Goldbach closure.

Coordinator follow-up: same-cycle 285d4ce038e39834f51e09e18aac88fecb33503f uses the extra unconditional small-prime moment to improve c to .053, and spectral02 4c717f1cfbeb180390353e7437b4c91e1af2745c strengthens the exceptionally sparse count globally. Both are separate results, not prerequisites of (5).