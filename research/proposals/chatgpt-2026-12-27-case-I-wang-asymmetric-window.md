# Case I: an asymmetric prime window from the two-slot argument of Wang

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, working from #138 at 568956ba2a7d981629464a63e8dc2713a458f67e.
- **Task ID:** issue #1 / lower complementary height / 3p+3 and simultaneous Case I.
- **Status:** conditional transfer from specified preprint inputs. The elementary geometry, analytic implication and finite checks are given below. No independent certification of the imported analytic proofs or computer certificate. Not a statement of full Lean verification or pointwise positivity.
- **Assumptions:** Yafu Wang, [Exact Endpoint Bounds and Uniform Growing-Order Additive Energy for the Binary Goldbach Exceptional Set](https://hexagonmath.org/pdf/2612.00686v1), version 1, §2.1, Proposition 5.3, §§6–8, especially the uniformity in (7.3) with both slot orientations, and the positive kernel at t=3087/25000. We retain the Dirichlet zero-line input of that manuscript, including the zeta case. The precise branch estimates used as hypotheses are restated below. No claim that Theorem 1.1 by itself implies the result.
- **Dependencies:** the Case I envelope and scope correction of PR #138. The result below does not use the preceding local conditional note at 568956b, whose smaller prime is on a different scale.

## Statement

Write t=3087/25000=0.12348 and

    R*(n) = #{(i,r) : i,r primes, n=i+r, 21n/100 < i < 24n/100}.

Subject to the input below, there are constants b,C>0 such that in every sufficiently large dyadic block [Y,2Y] the set

    A*(Y) = {even n in [Y,2Y] : R*(n) <= b n/log² n}

has size O(Y^t (log Y)^C). Every other even n has a common supply of witnesses for **all** ranks n/4 <= P <= n/2. Indeed i < 0.24 n < n/4 and r > 0.76 n > n/2. We do not vary the exceptional set with P.

Consequences with L=1+log(2Y):

1. At every fixed large prime p there are O(p^t log^C p) exceptional odd shifts 1<=j<=p/10 for 3p+j. Thus for each fixed 0<eta<1-t almost every prime j<=p^(t+eta) gives such witnesses. This follows from the prime number theorem and injection of shifts. For the next prime P after p the required rank condition holds eventually by the prime number theorem.
2. With j=3 fixed, at most O(Y^t L^C) primes p in [Y,2Y] can fail this window. This is injection in p and a bounded dyadic cover. In particular this also bounds the number of actual restricted failures at 3p+3. It does not preclude a single such failure.
3. Assuming the growing-order form of the same inputs, for any nonempty A contained in A*(Y), and 1<=k<=c log Y log log L/(log L)^2, the k-fold additive energy satisfies
   E_k(A) >= |A|^(2k) Y^(-t) L^(-C-11k), after enlarging C and reducing c. Here E_k counts ordered pairs of k-tuples of equal sum. The energy assertion transfers to either family of exceptional indices in 1 and 2 by affine invariance, with constants adjusted. For instance, a Sidon subset of exceptional shifts has size O(p^0.06174 log^C' p) since E_2 <= 2|A|². We cannot assume that arbitrary exceptional shifts are Sidon.

## Exact hypotheses from the two-slot method

For scale X, let L=1+log(2X). The following is one explicit way to state the inputs, separating the extension from the published-on-Hexagon theorem statement. Keep the finite branch expansion from Step 1 of Wang's Theorem 7.1, with its boxed and corrected kernel from §8. Let the two slot ramps be those in the next section. A branch has a signed coefficient e_s, a decomposed sequence W_s and a whole sequence V_s, with the roles of the two slots allowed to interchange. Use the whole-slot model M_s=rho_s g_R, R=floor(X^(1/30)), and F_s=Fourier(V_s-M_s). Assume:

* Physical sign and model positivity. The sum of the weighted physical convolutions is at most C1 L² times the number of prime pairs in the supports of the two slots, in their original order. The integrated boxed kernel has strictly positive mean m0. These are the sign and mean conditions of §§7–8 after correction, multiplied by the same nonnegative ramps in every term. Swapped branches are commuted back before comparisons.
* Model regularity as in Proposition 5.3(1),(4) and Theorem 7.1 Step 4. For each branch the whole density rho_s has bounded variation and equals its type mean times its slot ramp up to O(1/L). The other sequence is Z-rough, Z=ceil((2X)^t). On each subinterval I in its slot assume that the sum of W_s over a reduced residue mod d<=R differs from (sum_I W_s)/phi(d) by O_nu(X^(1-t/2+nu)), and that sum_I W_s equals its type mean times the sum of its ramp on I up to O(X/L). Equivalently one can take the individual model convolution formula of Step 4 with the ramps below as input.
* Mixed-integral estimate. For target sets A in [X,5X/4], put m=|A|, eta=L^-5 and S={alpha: |sum_{n in A} e(n alpha)| >= eta m}. If E_k(A)/m^(2k) <= X^(-t)L^(-C0-10k), assume
    integral_S |Fourier(W_s) F_s| = o(X)
  with ||Fourier(W_s)||_2 ||F_s||_2 << X L², uniformly. This is (7.2)–(7.3) and the whole-circle norm bounds of Step 4. For the count alone only k=1 is used.

The preprint treats W_s on arbitrary sharp subintervals of (X/4,X] in (7.3), then integrates indicators of ramp superlevel sets. Proposition 5.3 allows whole-slot ramps of Lipschitz constant 1000/X supported in [X/4,X]. Both facts matter since the decomposition can be on either side. These are the reasons to expect the stated inputs for our ramps. In particular we are NOT inferring a cutoff result from the mere count of unrestricted representations. The end-to-end formalization described at t=29/225 does not certify this change of ramps or the analytic instantiation at t=0.12348.

## Proof or derivation

### 1. Rectangles with a fixed positive overlap

Restrict the target n to [9X/8,5X/4]. In the left slot take the inner ramp w1 on [264X/1000,270X/1000] rising and falling with slope magnitude 1000/X, clipped at height one. Keep the original right ramp w2 on [X/2,X] of the same slope magnitude. On the entire left support,

    0.21 < 264/1250 <= i/n <= 270/1125 = 0.24,
    0.855 X <= n-i <= 0.986 X.

The upper endpoint of the left support carries zero weight, so the strict inequality i<0.24n is valid wherever the product is positive. The right ramp is identically one throughout the reflected support. On [0.265X,0.269X] both weights are one. Consequently (w1*w2)(n) >= 0.004X-1. The restriction changes neither the logarithmic type comparisons nor the finite kernel coefficients. The overlap constant decreases but stays independent of X. In particular a dyadic block has not been split into a growing number of pieces.

### 2. Model term

Expand g_R(v)=sum_{d|v,d<=R} a_d as in §2.1 of Wang. Since d<=R<Z, the congruence u=n mod d on the decomposed slot carries no rough mass unless (d,n)=1. For (d,n)=1, subtract (1/phi(d)) sum_u W_s(u) rho_s(n-u) from the same sum on u=n mod d. Abel summation with the class estimate and the bounded variation of rho_s bounds the difference by O_nu(X^(1-t/2+nu)). The unrestricted sum is independent of d. A second Abel summation using the unrestricted subinterval mean, then replacing rho_s by its type mean times the opposite ramp, gives the product of type means times (w1*w2)(n) plus O(X/L). Summing the branches gives

    sum_s e_s (W_s*M_s)(n)
      = S_R(n) [m0 (w1*w2)(n) + O(X/L)]
        + O_nu(R L² X^(1-t/2+nu)),

where S_R(n)=sum_{d<=R,(d,n)=1} a_d/phi(d). Here one uses the common unconditioned mean in the progression estimate before summing a_d, just as in Step 4: the density error is common to all reduced moduli. An unrelated O(X/(phi(d)L)) error for each d would not justify that factorization. The class errors use sum |a_d| << R L². Take 0<nu<t/2-1/30. The truncated singular series is uniformly bounded below on even n in this range by §2.1 (alternatively use the absolutely convergent series with tail O_epsilon(X^epsilon/R)). Thus the displayed model sum is at least c0 X for some c0>0, uniformly for large X.

### 3. Exceptional-set estimate

Choose b sufficiently small depending only on c0 and C1. At even n in our target interval with R*(n)<=b n/log² n, the physical sum is at most c0 X/2. Hence the sum of centered convolutions over any m such targets has absolute value >= c0 Xm/2. If the energy were as small as in the mixed-integral hypothesis, Fourier inversion on S would bound this by o(Xm) on S. Off S, Cauchy–Schwarz gives O(m L^-5 X L²)=o(Xm). There are only finitely many fixed branches. This proves the asserted local energy lower bound by contradiction. For k=1, E_1=m yields m << X^t L^(C0+10).

To cover [Y,2Y], take X_j=floor((8/9)Y (11/10)^j) for 0<=j<=7. The first left endpoint is <=Y, consecutive intervals overlap for all large Y because (9/8)(11/10)<5/4, and the last right endpoint exceeds 2Y. Each scale is comparable to Y. Summing gives the count. For energy choose a piece containing at least 1/8 of A and use monotonicity. The factor 8^(2k) is absorbed by L^k for large Y, and the ratios L(X_j)/L(Y)=1+O(1/L) cost a bounded factor in the stated growing range.

## First unsupported estimate / gaps

This is conditional on the imported kernel, mean and mixed-integral estimates with the stated ramp uniformity. We did not rerun Wang's 83,506-signature certificate or audit the entire spectral proof. The exact first check for a reviewer is the common unconditioned density in Step 4 for each orientation, together with the whole-box estimate for the narrower ramp. A cardinality or energy estimate allows a singleton exceptional set. Thus the proof does not settle a prescribed 3p+3. No rank-chain contradiction is asserted.

## Quantitative gain (or quantified obstruction)

Subject to these hypotheses, the exponent for exceptional shifts drops to 0.12348 up to logarithms when the small prime can occupy a fixed fractional window. The previous local result allowed i<=p^(2/3). This transfer does not improve that sublinear constraint. The abstract of Wroński's 2612.05348v2, quoted in the supplied list, describes two lower bounds on summand sizes, which by themselves cannot force this upper cutoff. We do not import 0.1146.

## Finite check and reproduction

The following self-contained Python script tests the wider target interval (0.21n,0.24n), not just the two ramps. All endpoints and counts are exact.

```python
from bisect import bisect_left, bisect_right
from math import isqrt
from fractions import Fraction as Q

assert Q(264,1250)>Q(21,100)
assert Q(270,1125)==Q(24,100)
assert Q(1125-270,1000)>Q(501,1000)
assert Q(1250-264,1000)<Q(999,1000)

M=600003
s=bytearray([1])*(M+1)
s[:2]=bytes(2)
for d in range(2,isqrt(M)+1):
    if s[d]:
        s[d*d::d]=bytes((M-d*d)//d+1)
pr=[i for i in range(3,M+1,2) if s[i]]
def count(n):
    lo=bisect_right(pr,21*n//100)
    hi=bisect_left(pr,(24*n+99)//100)
    return sum(s[n-i] for i in pr[lo:hi])
A=[(count(3*p+3),p) for p in pr if p<=200000]
print(len(A),sum(v==0 for v,p in A),max(p for v,p in A if v==0))
print(min((v,p) for v,p in A if p>=10000))
for p in [10007,100003]:
    J=[(count(3*p+j),j) for j in range(1,p//10+1,2)]
    print(p,len(J),min(J),J[1],sum(v==0 for v,j in J))
for v,p in A:
    if v: continue
    n=3*p+3
    P=pr[bisect_right(pr,p)]
    witness=next((i for i in pr if i<=P and s[n-i]),None)
    assert witness is not None
    print(p,n,P,witness,n-witness)
```

For the 17,983 odd primes p<=200,000, 16 windows are empty; the last is p=233, n=702. All 16 have a witness i<=nextprime(p). Among sampled p>=10,000 the minimum count is 18 at p=10,501. At p=10,007 and 100,003 the tests of 500 and 5,000 odd shifts respectively give no empty window, minimum counts 7 and 64. These figures test the geometry and finite examples only.

## Next action

Check the analytic inputs independently, especially the two slot orientations. To remove individual exceptions one needs an additional pointwise argument. For a singleton the normalized energy is one, so the small-energy premise of (7.3) is unavailable.
