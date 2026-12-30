# Wall II. A lower bound for the absolute rough-cell majorant

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research source `5cf057d15f9943e516c8abe5dc8f943d7bc88a50`.
- **Task ID:** issue #1, Wall II, primo-radius for 3p+3, the reciprocal large-prime sector.
- **Status:** proposed proved counter-obstruction to a specified absolute-value majorant, pending independent audit. Not a counterexample to Goldbach, nor a lower bound for the true prime-conditioned error. No effective starting height or Lean check.
- **Assumptions:** classical PNT with de la Vallee Poussin error, reciprocal-prime Mertens estimate, also obtained by partial summation of that PNT; elementary triangle and support inequalities. The actual-prime upper sieve is NOT an assumption for the lower bound here.
- **Dependencies:** [Smoothed rough-cell cancellation](chatgpt-2026-12-28-wall-II-smoothed-rough-cell-cancellation.md), called SR, especially §§1–5 (definition of kernel and of the absolute majorant). [Large-prime reciprocal sector](chatgpt-2026-12-28-wall-II-large-prime-reciprocal-sector.md), called LP, for the target error o(M/log N). The lower bound below is an independent calculation on the exact deterministic kernel, and does not assume the correctness of the analytic upper bound in SR.

## Statement

Retain SR notation: even N, L=log N, ell=log L, h=B ell+O(1) for fixed B>0, Z=L/10^6 (scale zero), y=exp(Z/2), M=cNS(N) where c>0 is the integral of the fixed nonnegative prime-source window and S is its Goldbach singular series. Set

    psi(s)=630 s^4(1-s)^4 on [0,1], zero elsewhere,
    dnu(t)=psi(t/h-1) dt/h on [h,2h],
    J(x,v)=integral (v+t-x) 1_{-t<x<v+t} dnu(t), -1<=v<=0,
    J_a(x,v)=sum_{d|a} mu(d) J(x+log d,v).

Let A0 consist of all squarefree a<=N^(.0001), coprime to N, supported on primes <=y. Define the following **nonnegative deterministic reference quantity**, using prime rough divisors u only:

    C(N,v) = (M L/Z^2) sum_{a in A0} (1/a)
                 sum_{u prime > N^.4} |J_a(log(u/sqrt(N)),v)|/u.          (1)

The function J_a has compact support, so the inner sum is finite. At scale zero the sieve-to-norm estimate of SR (4)–(6) replaces the actual one-free-variable prime-conditioned count by a multiple of NS b0(a)/(a u Z^2), then sums nonnegative absolute cell magnitudes with log weight L and sup over v. Expression (1) is a **subsum of that resulting majorant** up to fixed normalization c, since b0(a)>=1, prime u in this exponent range are y-rough, and a,u are coprime whenever the kernel is nonzero. It is not a count of actual rows n=N-i.

Put

    H0=log(2)-1/2,
    sigma0=2-log(2 log(2))/H0=0.30888414197220... .

For every fixed sigma>sigma0, uniformly for -1<=v<=0 and all sufficiently large even N,

    C(N,v) >>_{B,sigma,w} M (ell/L)^sigma.                               (2)

In particular one can use the explicit parameter H=1/4 and obtain

    C(N,v) >> M (ell/L)^sigma_1,
    sigma_1=2-4 log(3/2)=0.37813956756734... .                           (3)

Thus the scale-zero positive reference majorant is already asymptotically much larger than M/L, even with prime u and fixed v in the actual source window (for example v=log(.775)). This makes the gap in SR structural for the specified norm-majorant route: reducing the numerical Fourier losses in its upper bound alone cannot drive this reference quantity to o(M/L). The result does NOT rule out cancellation between cells or a sharper weighted/free-variable estimate that does not use this majorant.

## Proof or derivation

### 1. Construct a sparse family of small parts

Choose fixed H>0, R=exp(H)>1, 0<theta<=1, satisfying

    eta=(1+2^(1+theta) H)/((1+2H) R^theta) < 1.                         (4)

We will select them explicitly in §5. Let U=A h for a sufficiently large fixed A, with A B>10. Use successive disjoint prime blocks

    P_j = {q prime, q not dividing N : U R^j < log q <= U R^(j+1)}.

Take j=0,...,k-1 where k is the largest nonnegative integer with U R^k<=Z/2. Let F_j be the set of products using either no prime or one prime from each block P_0,...,P_(j-1). In particular F_0={1}. Every a in F_k is squarefree, coprime to N and supported below y. Moreover

    log a <= sum_{j<k} U R^(j+1) < (R/(R-1)) Z/2.

For the choices of H in §5 one can take H>=H0 and H<=1/4, hence R/(R-1)<6. Thus log a<3Z=3 L/10^6<.0001 L. Therefore F_k is a subset of A0. This also verifies the scale-zero product selection of SR for such a.

For H_j=sum_{q in P_j} 1/q, Mertens with the usual O(1/log x) error gives (equivalently, integrate the PNT on the block with weight 1/t; its error beyond exp(U R^j) is O(1/(U R^j))):

    H_j = H + O(1/(U R^j) + L exp(-U R^j)).

The second term bounds the primes dividing N, since there are O(L) of them. As U=A(B ell+O(1)) and AB>10, the sum of absolute errors over j<k tends to zero uniformly in N. Consequently, for fixed positive t,

    product_{j<k}(1+t H_j) = (1+t H)^k (1+o(1)),                       (5)

also uniformly for every initial segment of the product. In particular H_j is bounded by a constant depending on H.

### 2. A lower rather than an upper norm estimate

Fix v and use F=J_a(.,v) with a in F_j. Its support is contained in the union of at most tau(a) intervals of length 4h. This holds without any separation condition on the subset sums of the logarithms of the primes dividing a. For q in P_j the exact identity is

    J_(aq)(x,v) = F(x) - F(x+log q).

For any real shift z, the elementary inequality |s-t|>=|s|+|t|-2 min(|s|,|t|) gives

    ||F-F(.+z)||_1
      >= 2||F||_1 - 2 integral |F(x)| 1_{x+z in supp(F)} dx.             (6)

The support indicator in (6) can be replaced by the containing union of intervals.

For fixed x, log q with x+log q in this union belongs to at most tau(a) intervals of length 4h, intersected with (U R^j,U R^(j+1)]. The reciprocal prime mass of each is O(h/(U R^j)), uniformly in x. To verify this without a short-interval PNT, partition the log-coordinate into unit intervals. In any unit interval [s,s+1] intersecting the block, the upper bound pi(e^(s+1))<<e^(s+1)/(s+1) gives reciprocal mass O(1/(U R^j)); at most O(h+1) intervals are needed. Since h>=1 eventually this proves the claim. Endpoint intervals cause the same constant loss.

Sum (6) over q with 1/q. The overlap integral is at most both H_j ||F||_1 and C h tau(a) ||F||_1/(U R^j). In particular, by min(1,t)<=t^theta and H_j bounded,

    sum_{q in P_j} ||J_(aq)||_1/q
       >= 2 H_j ||J_a||_1
          - C_H,theta (h tau(a)/(U R^j))^theta ||J_a||_1.                (7)

All constants are independent of v. This is the step that allows many more small parts than a superincreasing-log (disjoint-support) construction.

### 3. Accumulate the weighted norm, charging accidental overlaps

Write W_j=sum_{a in F_j} ||J_a||_1/a, K0=||J||_1. Set

    P_j^*=product_{i<j}(1+2 H_i),
    Q_j^*=product_{i<j}(1+2^(1+theta) H_i).

The elementary upper bound ||J_a||_1<=tau(a) K0 and unique block factorization give, exactly,

    sum_{a in F_j} tau(a)^theta ||J_a||_1/a <= K0 Q_j^*.

Using (7) and including the option not to choose a prime in the new block,

    W_(j+1) >= (1+2 H_j) W_j - C_H,theta (h/U)^theta R^(-j theta) K0 Q_j^*.

Divide by P_(j+1)^*. The sum of normalized errors is at most

    C'_H,theta (h/U)^theta K0 sum_{j>=0} eta^j

by (5), with an absolute factor for the finite-product errors. Choose A=U/h so large that this is at most K0/2. This is possible because eta<1 and theta>0, and A can be fixed independently of N,v. Increasing A does not change (5) or the asymptotic number of blocks. As W_0=K0, iteration yields

    W_k >= (K0/2) P_k^* >> K0 (Z/h)^lambda,
    lambda=log(1+2H)/H.                                                  (8)

Here R^k is within a fixed factor of Z/(2U), and A,R are fixed. Also directly by nonnegative integration,

    K0 = integral (v+2t)^2/2 dnu(t) >= h^2/2,

since h>=1, v>=-1, t>=h. Thus uniformly in v,

    sum_{a in F_k} ||J_a(.,v)||_1/a >> h^2 (Z/h)^lambda.                (9)

This argument is deterministic. No independence of the actual prime source i or arithmetic parity is used.

### 4. Realize the norm with prime rough divisors in the majorant

For a in F_k the nonzero support x is inside [-2h-log a,2h]. Thus the corresponding u ranges in [N^.49,N^.51] for sufficiently large N (in fact much narrower). Every prime u here exceeds N^.4 and is coprime to a. For fixed a and v put g(x)=|J_a(x,v)|. The function is continuous and of bounded variation, with

    sup g + TV(g) << h tau(a).

For the base kernel this follows by averaging the original translated one-sided strips: each strip has height <=4h and variation <=8h, including its lower jump. Translation, summation and taking absolute values do not increase the stated bound except by tau(a).

By the classical PNT with exponential error, partial summation in u, weighted by 1/u, gives uniformly for all such a, v,

    sum_{u prime >N^.4} g(log(u/sqrt(N)))/u
        = integral g(x)/(L/2+x) dx
          + O(h tau(a) exp(-c0 sqrt(L)))                              (10)

with some absolute c0>0 (polynomial factors in L are absorbed by decreasing c0). To check this directly, use the Stieltjes prime counting function on the common support interval. The deviation of its reciprocal-weight measure from dt/(t log t) is bounded on all subintervals by O(exp(-c0 sqrt L)), using endpoints >=N^.49 and partial summation over at most O(L) log-length. Applying the bounded variation estimate gives (10). In particular the main term is at least ||J_a||_1/L on this support.

Multiplying (10) by 1/a and summing over F_k introduces an error at most

    O(h exp(-c0 sqrt L) product_{j<k}(1+2H_j)),

since sum tau(a)/a=P_k^*. This is negligible relative to (9)/L. Hence by (1) and nonnegativity,

    C(N,v) >= (M L/Z^2) sum_{a in F_k} 1/a
                        sum_{u prime>N^.4} |J_a(log(u/sqrt(N)),v)|/u
             >> M (h/Z)^(2-lambda)
              >>_{B,H,theta} M (ell/L)^(2-lambda).                     (11)

No distribution of i in a progression to modulus au has been used: the prime u in (10) is a summation index of the nonnegative reference majorant only.

### 5. Explicit exponent and limiting parameter

Take H=theta=1/4. Then R=exp(1/4), lambda=4 log(3/2), and (4) holds exactly: 2^(5/4)<2.379 since 2379^4>32*1000^4, while

    (1+2.379/4)/(3/2) < 1+1/16+1/(2*16^2) <= exp(1/16).

Numerically eta=.99866094128374..., sigma_1=2-lambda=.37813956756734..., proving (3).

For the limiting exponent, the theta derivative of log eta at theta=0 is

    [2 H log 2/(1+2H)] - H.

It is strictly negative for H>H0=log 2-1/2. Thus for each H in (H0,1/4] choose theta>0 sufficiently small for (4). The continuity of 2-log(1+2H)/H at H0 shows that for every fixed sigma>sigma0 one can choose these parameters with 2-lambda<sigma, and (11) implies (2). There is no uniform estimate as sigma approaches sigma0: the necessary A and starting height may diverge. Neither theta=0 nor H=H0 is used in the proof.

## First unsupported estimate / gaps

The nonnegative reference quantity in (1) is not the actual absolute rough-cell sum for prime i. In particular (2) cannot be substituted as a lower bound for that actual sum, for a signed error in LP, or for the dyadic D_low. It only shows that if one estimates the one-free-variable counts by the nonnegative uniform sieve majorant of SR and then tries to sharpen the remaining harmonic sum to o(M/L), the latter desired estimate is false. Using extra cancellation in the counts, or preserving signs across distinct cells, is not ruled out. The fixed-cutoff strip is also not covered by this obstruction. The threshold adequate for closure at arbitrary r still needs a genuine signed estimate at o(M/L). The theorem here needs sufficiently large N, not a numerical threshold.

## Quantitative gain (or quantified obstruction)

The previous upper estimate M (ell/L)^.08606919 for the smoothed absolute-cell approach left open whether improving the harmonic-norm estimate could attain o(M/L). Equations (2)-(3) prove the contrary for the specified positive reference majorant. Already at one scale, restricted to prime rough divisors exceeding N^.4, it exceeds M/L by at least a factor of order L^.62186 ell^.37814 at the explicit parameter. With fixed exponents approaching sigma0, the factor can be made L^(.6911-epsilon) times a positive power of ell. This does not establish an optimal exponent for the norm: there remains a gap between this lower exponent and the previous upper exponent. The significance is that the target 1 is excluded for the reference approach regardless of where the optimal exponent lies.

## Finite checks

The following Python diagnostic checks (6) and the recursion in §3 for a sampled finite grid with the very same smooth kernel and artificial blocks of two log-shifts each. These are arithmetic/norm checks, not a model of the actual prime rows. The strict explicit parameter inequality is checked additionally by integer/rational inequalities. Python and NumPy available; Lean/lake not available. This cycle used no paid API call or rerun. The last visible bounded API run 52242977483 remains failed with no usage artifact (previous report: 900-second timeout, conservative proposal guard USD 2.380952, not actual consumption); no new consumption is inferred.


```python
from math import exp, log, comb
import numpy as np

# Finite grid: kernel from the note, with h=1, v=-1/4.
# Each artificial block has two log-shifts and total harmonic mass 1/4.
# This checks the norm recurrence, not an asymptotic prime estimate.
step=64
v=-.25
x=np.arange(-2*step,2*step+1)/step
def moment(k,s):
    return 630*sum((-1)**j*comb(4,j)*(1-s**(5+k+j))/(5+k+j) for j in range(5))
def ker(x):
    s=max(0.,-x-1,x-v-1)
    if s>=1:return 0.
    return max(0.,(v+1-x)*moment(0,s)+moment(1,s))
base=np.array([ker(t) for t in x])
H=.25
R=exp(H)
W=np.zeros(8); loss=np.zeros(7)
nodes=[0]*8
def norm(f): return np.sum(np.abs(f))/step
def walk(f,j,p):
    n=norm(f); W[j]+=p*n; nodes[j]+=1
    if j==7:return
    walk(f,j+1,p)
    for z in (.2,.8):
        shift=round(step*8*R**j*(1+z*(R-1)))
        F=np.zeros(len(f)+shift)
        F[:len(f)]+=f
        F[shift:]-=f
        overlap=np.sum(np.minimum(np.abs(f[shift:]),np.abs(f[:-shift])))/step if shift<len(f) else 0.
        nnew=norm(F)
        assert nnew+1e-10>=2*n-2*overlap
        assert nnew<=2*n+1e-10
        loss[j]+=2*p*(H/2)*overlap
        walk(F,j+1,p*H/2)
walk(base,0,1.)
for j in range(7):
    assert W[j+1]+1e-9>=(1+2*H)*W[j]-loss[j]
    assert W[j+1]<=(1+2*H)*W[j]+1e-9
print('nodes',sum(nodes),'translations',sum(nodes)-1-(sum(nodes[:-1])))
print('normalized', [round(W[j]/(W[0]*(1+2*H)**j),9) for j in range(8)])
theta=.25
eta=(1+2**(1+theta)*H)/(1+2*H)*exp(-theta*H)
sigma=2-log(1+2*H)/H
print('eta',eta,'sigma',sigma,'limiting sigma',2-log(2*log(2))/(log(2)-.5))
assert 2379**4>32*1000**4
assert (1+2.379/4)/1.5<1+1/16+1/(2*16**2)
```

```text
nodes 3280 translations 2186
normalized [1.0, 1.0, 1.0, 0.999998666, 0.996851927, 0.989745453, 0.981450587, 0.972013371]
eta 0.9986609412837449 sigma 0.37813956756734246 limiting sigma 0.30888414197220704
```

## Next action

Retain the sign mu(u) across different rough cells and the true prime-conditioned count in the free variable. Start with u prime, where mu(u)=-1 is fixed: any improvement must come from signed J_a variation between nearby u, or the count of prime i across corresponding v=N-i intervals. For squarefree n with two reciprocal large primes also test the paired cell involving u -> b/u. The absolute reference obstruction says that a stronger Fourier norm bound alone at the required 1/log(N) scale is not a viable next target.
