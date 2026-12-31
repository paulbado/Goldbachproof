# Wall II: complementary balanced-strip cap 4000/119 by aggregate zero density

- PI Idriss Olivier Bado; 31 Dec 2026 UTC, independent sieve lane.
- Main source 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; direct research dependencies f07d5e8520236c995c0dc6a7c1b2d8c6ac425291 (common zero kernel proof) and 604ddabb6a105f86de1d2506d34a2d94b7d6b0c6 (exact margins). Inherited squarefree/Mellin/hybrid LS/Selberg reduction from a34197046a248dc80f67abe679416f5fb7d208c0, blob 450f8c0a1ee477d354433c499bdf66494b5a5f18, source 9a6a255abb919511f1b4e60bc5d7113f275bc9f7. All inherited reductions remain subject to independent audit. The primary zero-density and VK references, with scope, in direct dependency are unchanged.
- Status: new local asymptotic arithmetic cap proposal with proof for the complementary balanced strip, no arbitrary-subset or effective P0 claim. This yields a candidate arithmetic input sharper than cap34, but no global Wall II, Lemma Omega or Goldbach closure. No paid calls/reruns, no Lean/lake executable, no main edit.

## 1. Statement and scope

Let N,P satisfy K=log_P N in [5/3,1.68]. For full prime dyads q~Q,r~R with u=log_P Q,t=log_P R,s=u+t, assume u>=.5,u<=t,s in [1.291,1.414], t<=.6801. Define J=sum_(q,r) # {ell prime:3<=ell<=P, qr divides N-ell}, H=(P/log P)(sum_q 1/q)(sum_r 1/r). For fixed A we establish, subject to inherited reduction audit,

    J <= (4000/119+o(1)) H + O_A(P/log^A P).               (BZ-MIX)

Equivalently limiting incidence density <=(4000/119)/(ut) on this strip, with strict constant gap 34-4000/119=46/119. No arbitrary q/r-subset statement. The proof actually works on the expanded full-dyad domain u,t<=.6802, s>=1.2909, yielding u,t>=.6107,s<=1.3604. This ensures local domination across the closed .6801 boundary when combined with the stronger t>=.6801 cap (20000/1599)/(ut) from f07d5e85. Use fixed smooth dyad majorants, weighted by log(p)/log Q or log R as before; let smoothing thickness tend to zero after P→∞. Cover local neighborhoods by full dyads, sum additive errors, use reciprocal-prime PNT; thus domination includes possible weak-limit boundary concentrations.

## 2. Arithmetic/Mellin setup; estimates valid for ALL conductors at reduced level

Use inherited squarefree Selberg splitting and character/Mellin-polynomial reduction exactly as in f07d5e85, now with lambda=.0595=119/2000. Conductors f~F=P^a, x=log_P(ec) where e=(d,N), b=d/e, c|b/f, z=K-s-x, Z=P^z; a+x<=lambda (constant dyad endpoints harmless). Denote normalized prime polynomials A,B and cofactor polynomial C as there, with same primitive chi and same sign tau. For f=1 subtract C_cont. On |tau|<=P^(K-1+.00001) put theta=K-1+.00001, D=theta+2a. This K-dependent upper height, not blanket .68001, is used in algebra below. Tail is negligible by arbitrary fixed Mellin decay. Then D<=.79901.

Every conductor is now in range of the previous prime-power replacement and explicit-formula trick: hybrid LS energy of A-A* (resp B-B*) is O(log^C P (Q+P^D) Q^(-3/2)). Power margin min(1.5*.6107-.79901,.6107/2)>=.11704. AC,BC,A*C,B*C L² energies in (chi,tau) are O(log^C P) since their convolution coefficients are bounded by O(d_2(n)/(QZ)) or /(RZ) and their support exponents at least K-.6802-lambda>=.926966...>D. The two replacement errors are therefore power-saving on the complete conductor dyad by Cauchy with the OTHER prime-cofactor product as in f07d5e85, with no prime powers substituted in the arithmetic sieve.

For |tau|<=P^.1, periodic summation of nonprincipal chi, or Euler summation of the principal discrepancy, gives O(f(1+|tau|)/Z). Its exponent at most .1-K+s+a+x<=-.146766..., and the summed AB L1 moment is bounded by hybrid LS because .1+2lambda=.219<.6107. Thus power saving for every conductor/modulus block, including f=1.

For higher |tau|, use Mellin explicit formula for BOTH smoothed Lambda-polynomials A*,B*, now up to height T_K=P^(K-1+.00001). Along Re(s)=-1/2 contour, trivial and contour terms O(P^(-u)log^C P) or O(P^(-t)log^C P), principal pole rapidly decays; omitted zeros outside [(P^.1)/2,2T_K] in absolute ordinate have arbitrary inverse power by kernel decay and unit zero count. Relative to the other prime-cofactor L² product, uniform pointwise contour error times sqrt(total measure) saves >=.6107-.79901/2=.211195. For the product error of the two contour terms use trivial bound on C and total measure <=P^D log^C. Principal C_cont is rapidly decaying on this high range. Therefore the common-positive-zero-kernel estimate of f07d5e85 applies throughout this deeper conductor range. Weighted Chebyshev covariance (same chi, same tau sign, same zero set) combines the weights into P^(-s(1-beta)); no cross-character independence assumption.

## 3. Density moments: full algebra

For beta strata of width 1/log P, sigma their lower endpoint clipped at .5,.83,.75 etc, h=1-sigma. The beta<=.5 stratum uses h=.5 and count O(P^D log P) by unit zero count. For h<=.5 all zero-density bounds follow from MV III Theorem28.3/Cor28.4 (under uniform F,T>=1), with pure logarithmic loss:

    d(h) = 12/5 universally;
    d(h) = 3/(1+h) (Ingham), all 0<=h<=.5;
    d(h) = max(2.01,3/(2-3h)) (Huxley, eta=.01), 0<=h<=1/3.

The aggregate count is O(P^(d(h) D h) log^C P) (F~P^a, T_K as above); factors 2 from dyad enlargement only change fixed constants. The k-th cofactor moment hybrid LS on C^k gives O(log^C P (1+P^(D-kz))). The common kernel weighted Hölder estimate from f07d5e85 therefore bounds each stratum, after including outer P^(-a-x), by log^C P times P^(E_k), where

    E_k=-a-x+h[(1-1/(2k)) d(h) D-s] +(D-kz)_+/(2k).

Crucial for all a+x<=lambda: 3z-D=2K-3s+1-.00001-2a-3x >=2*(5/3)-3*1.3604+1-.00001-3lambda=.07362333...>0. Hence k=3 never has positive part. We prove a uniform choice k=2 or k=3 giving negative margin, except possibly h=a=x=0 where VK/outer conductor suppression handles log savings.

### 3A. Near-one branch 0<=h<=.17

Use Huxley d=2.02 (upper bound valid since 3/(2-.51)<2.02 and eta=.01), k=3. Then

    E3 = -a-x+h[(5/6)d(theta+2a)-s]
       <= -.14 h -.42 a - x.

Indeed s0-(5/6)*2.02*.68001=.1462165 and 1-(5/3)*2.02*.17=.427666.... Note the FULL -x is retained: the unweighted integral before multiplying P^(-a-x) is bounded by log^C P P^(-.14h+.58a), independent of x. This is essential for summing e,c harmonically near one.

### 3B. h>=.17 and D-2z<=0

Use k=2. With d<=12/5 for h in [.17,.3], expansion

    E2 <= h(1.224018-1.2909)+a(3.6h-1)-x
       <= -.17*(1.2909-1.224018)+.08 lambda = -.00660994.

For h>=.3 use Ingham d<=30/13 and h d<=1, so

    E2 <= .3*((3/4)*(30/13)*.68001-1.2909)+lambda/2
       = -.0044378846... .

### 3C. h>=.17 and D-2z>0

Take a convex combination to bound min(E2,E3), with weights 2h and 1-2h (both nonnegative on h<=.5). The combination removes s:

    min(E2,E3) <= 2h E2 + (1-2h)E3
       = -a-x+h[(d(h)(5-h)/6 + 1/2)D-K+x] =: E*(h).

For h in [.17,.25], Huxley eta=.01 gives d(h)=3/(2-3h) since at h=.17 this is >2.01. Then A(h):=d(h)(5-h)/6+1/2=(7-4h)/(4-6h), and h A(h) is convex: A'>0, A''>0, hence (hA)''=2A'+hA''>0. Thus for fixed (K,a,x), E*(h) is convex on [.17,.25], bounded above by max of its endpoint values.

At h=.17, A=316/149>1 and -1+2hA<0, -1+h<0. Hence maximizing over a,x>=0 gives a=x=0. Since D=K-1+eps+2a and A-1>0, maximize K=1.68, obtaining E*(.17)<=-.04043129...

At h=.25, d=12/5 and A=12/5; expansion gives

    E*(.25) = (7/20)K -3/5 +(3/5)eps + (1/5)a -(3/4)x
             <= -.011994+.2*.0595 = -.000094.

For h in [.25,.5], use Ingham d=3/(1+h), so A=3/(1+h). Holding K,a,x fixed, the derivative of E* is 3D/(1+h)^2-K+x, which is <=3*.79901/(1.25)^2-5/3+.0595=-.0730674666... . Hence E* is decreasing from h=.25, and has the same fixed negative margin throughout. All contributions from h>=.17 therefore have a uniform power saving >=.000094 in the normalized weighted error, prior to harmless P^{o(1)} factors.

## 4. Logarithmic losses and exceptional zeros: all conductor weights

The exact outer expression inherited is

    log^C P sum_(e|N) d(e)^J/e sum_c d(c)^J/c²
        sum_F (max_(f~F) d(f)^J)/F * sum_(f~F)sum_chi^* integral |ABC|.

For 3B/3C use their fixed power saving including -a-x; the remaining factors (e divisor count, harmonic c sum, divisor weights, logarithmic F/height/strata) cost at most P^{o(1)}. For 3A retain d(e)^J/e and d(c)^J/c² EXACTLY because integral prior to outer weight is O(log^C P P^(-.14h) F^.58). Their sums cost polylog; for example sum_(e<=N) d(e)^J/e << log^C_J N by elementary divisor-power bound, and c sum converges. For all f~F with F>=log^M P, d(f)^J <= C_(J,.1) f^.1, so the normalized conductor factor is O(F^(-.32)). Choose fixed M large depending on A and fixed inherited log exponents. For F<log^M P, the retained zeros' heights [(P^.1)/2,2T_K] exclude any exceptional real zero and admit the VK region from Khale/zeta references in f07d5e85. Thus h>=delta up to the stratum clipping, delta>>_M (log P)^(-2/3)(log log P)^(-1/3). The factor P^(-.14h) absorbs all fixed logarithmic losses. This yields arbitrary log saving uniformly for small F even when h tends to zero. Neither high-conductor VK nor additive epsilon in the zero-density theorem is used.

The already power-saving contour, prime-power, low-t and Mellin-tail errors remain so after outer sums. Accordingly the inherited divisor-weighted sieve error sum is O_A(P/log^A P) over squarefree d<=P^.0595 for every fixed A.

## 5. Constant and checks, remaining lock

Selberg square at level P^(lambda/2) (weights and normalization from inherited source), small primes ell below threshold contribute O(P^(lambda/2)) (at most 3 prime factors >P^.6107), main 1/log D_s times X. This gives 2/lambda=4000/119=33.613445378... <34, after smoothing thickness→0. Uniform full-dyad weak-limit transfer as in §1 and previous proof. Together the two same-kernel caps cover the full unmarked ordered dyad geometry s∈[1.291,1.414], u>=.5, u<=t: cap 12.5078 for t>=.6801, cap33.61345 for t<=.6801; boundary overlap uses the stronger cap. This is a new asymptotic arithmetic input to any geometric certificate requiring unrestricted cap34, not itself a closure of any global deficit inequality.

The companion rational verifier checks 16 strict inequalities, including 47/500000=.000094 small margin and 46/119 cap-to-34 gap. Additional floating point stress-test of candidate larger lambda: naive k2/k3 scheme at lambda=.067, K=1.68, a=.067,x=0,h=.25,s near1.3542 yields both exponents positive (~.00135). Thus this proof does not assert cap30 or simply rerun a failed larger level. Fixed parameters lambda=.0595 and eta=.01 are deliberate. Lean/lake not available, no formal verification claimed. First locks: independent review of this analytic input and inherited squarefree/Mellin reduction; rigorous integration into the separate geometric inequality with all bin constraints and all s outside the covered core. No claim of effective P0 or conjecture closure.
