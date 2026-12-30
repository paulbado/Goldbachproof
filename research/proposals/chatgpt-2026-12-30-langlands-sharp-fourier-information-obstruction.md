# Sharp two-sided Fourier-information obstruction to Langlands/GRH coset compression

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic audit).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** e0000363af1708b4bd32d9e0ecc0d95f6f67328f (character cost of forbidden-gap squares), PR #121.
- **Task ID:** issue #1 / Mur II / uniform large residue and possible Langlands transfer.
- **Status:** proved finite Fourier extremal lemma and exact two-sided countermodels to a proposed inference from individual character estimates plus exact low-index coset tests. Conditional interpretation under ordinary Dirichlet GRH only; no counterexample to a statement about actual primes, and no closure.
- **Assumptions:** finite abelian character orthogonality and Fourier inversion. Classical divisor bound for cyclic low-order count. Only transfer to estimates for normalized prime probabilities uses GRH (Montgomery–Vaughan, *Multiplicative Number Theory I*, Thm 13.7, Cor. 13.8). No hypothesis about the anonymous release is required for the lemma.
- **Dependencies:** preceding e000036 note. Read again the external [MIT verification](https://math.mit.edu/~drew/gln/) on 30 Dec (update 29 Dec 15:31 UTC: 5 passed, 1 running, 2 no verdict), and [challenge](https://math.mit.edu/~drew/gln/challenge/Challenge.lean). In particular `MainClauses.ArithmeticGeometry.Growth.AllSums` supplies continuation/functional equation/conductor data and `Growth.AllPairs` concerns same-place tensor products. The `PrimeSum` definition is a fixed-data big-O, not a joint character-error cancellation bound uniform in growing modulus and prescribed residue. No Goldbach search match in the challenge. The source's own claimed GRH is not being certified here; even standard GRH conditionally supplied does not close this inference.

## Statement

Let G be a finite abelian group of size n, let S be an inverse-stable subset of its character group containing the principal character 1, and let T be the complement. Assume t=|T|>0. Let a be a target element, and mu range over probability measures on G satisfying

    muhat(1)=1, muhat(chi)=0 for chi in S minus {1},
    |muhat(chi)| <= e for chi in T,

where muhat(chi)=sum_x mu(x) conjugate(chi(x)) and e>=0. No other constraints are imposed.

Then

    inf mu(a) = max(0,1-t e)/n.                         (1)

If e |S| <= 1, also

    sup mu(a) = (1+t e)/n.                              (2)

In particular, exact distribution on every multiplicative coset of index <=L, together with uniform tiny errors in all untested individual characters, can coexist with an entirely empty target residue and an alternative model having many times the uniform target mass.

More generally, for inverse-symmetric bounds e_chi>=0 for chi!=1, the minimum is exactly max(0,1-sum_{chi!=1} e_chi)/n, regardless of the group. This covers nonuniform conductor-dependent bounds and exact tests (e_chi=0).

## Proof or derivation

Set E=sum_{chi!=1} e_chi, and b_chi=e_chi/max(1,E). Fourier inversion gives the lower bound n mu(a)>=1-E. Positivity gives the other lower bound 0. Define

    mu_minus(x) = (1 - sum_{chi!=1} b_chi chi(x a^{-1}))/n.

The sum is real because b_chi=b_{chi^{-1}}. Its absolute value is at most sum b_chi=min(E,1). Thus mu_minus is nonnegative, has total mass one by orthogonality, and attains the lower bound at a. Each nonprincipal Fourier coefficient is -b_chi conjugate(chi(a)), so all the stipulated bounds are respected. This proves exact sharpness and gives (1) by specializing e_chi=e on T and zero on S minus {1}.

For the upper bound with uniform e use the triangle inequality to obtain n mu(a)<=1+t e. Define

    mu_plus(x) = (1+e sum_{chi in T} chi(x a^{-1}))/n.

At a the claimed upper bound is attained. At x!=a, the sum over all characters is zero; hence the sum over T is minus the sum over S, of absolute value at most |S|. Under e|S|<=1 the measure is nonnegative everywhere. Orthogonality again gives the stipulated Fourier data. This proves (2).

For G cyclic of order n, take S to include precisely the characters of order <=L. For every subgroup H of index j<=L, the indicator of any coset has Fourier support contained in H-perp, whose characters have order dividing j. Hence all cosets of such subgroups have exactly their uniform mass under either model. This is stronger than a numerical GRH-style estimate for these cosets.

There are at most sum_{j|n,j<=L} phi(j) <= L tau(n) such low-order characters. (For a cyclic group the number of characters of exact order j is phi(j).) This elementary bound is enough.

### Consequence for large residue moduli in the project

Take a prime q of size P^theta with fixed 1/2<theta<1, and a reduced residue a=N mod q. The unit group has order n=q-1. Let L<=P^(1/2-delta) with fixed delta>0. Then |S|<=P^(1/2-delta+o(1)) and t~n, since tau(n)=n^o(1). Choose e=P^(-1/2) (even smaller than the standard normalized GRH error allowance O(P^(-1/2) log^2 P)). Then t e->infinity and e|S|->0.

Our two probability measures consequently have *exactly* uniform mass on every subgroup coset of index at most L, and every remaining character moment has absolute value at most P^(-1/2). Nonetheless their target masses are

    mu_minus(a)=0,
    mu_plus(a)=(1+t P^(-1/2))/n ~ P^(-1/2),

where the uniform target mass is 1/n~P^(-theta). The upper model has excess factor ~P^(theta-1/2). In particular, at theta=.64 this is a factor P^.14; at theta=.9 it is P^.4. Both one-residue lower and upper bounds are therefore not established by the specified character information, even when low-index coset tests are exact. These are finite positive probability models, not actual prime data and not counterexamples to standard GRH, Langlands, or Lemma Omega. They show precisely why a deduction from *only* those constraints would be invalid.

For a genuine fixed-height closing estimate, prime-count errors at each character must be combined with their phases at the prescribed N. Writing theta(P,chi)=sum_{ell<=P prime} chi(ell) log ell, the nonprincipal sum at modulus q is

    R(P,q,N) = sum_{chi!=1} conjugate(chi(N)) theta(P,chi).

After division by phi(q) this is the discrepancy from the reduced total prime weight divided by phi(q). To obtain a relative o(1) uniform asymptotic via this expression requires R=o(P) uniformly over the relevant q,N; for an upper factor C>1 a sufficient target is R<=(C-1+o(1))P. Character-by-character GRH and the cited fixed trace prime-sum clauses do not provide this signed cancellation. A bound only averaged in N would not establish the required uniform conclusion. Same-place tensor products do not directly evaluate two shifted prime arguments.

If one insists on obtaining positivity using only exact-zero modes and absolute individual budgets, (1) requires t e<1. Even at optimistic e=P^(-1/2) this means that all but fewer than sqrt(P) of the n-1 nontrivial modes must be exactly controlled, or their error budgets must sum to less than one. This is a precise quantitative threshold for trying to use more automorphic trace information. Additional tests with products of characters that enlarge S are covered by the same criterion; products are not assumed invisible if their character is actually tested.

## Exact finite checks

Use cyclic groups of orders n=q-1 and character order cutoff L. For a=identity define Ramanujan kernels C_j(x)=sum_{k: exact order j} exp(2 pi i k x/n) (characters written using a generator). They are integers via C_j(x)=sum_{d|gcd(j,x)} d mobius(j/d). Set C_T=sum_{j|n,j>L} C_j. The numerator of the lower model with e>=1/t is t-C_T, denominator n t. Its total mass, nonnegativity, target zero, all subgroup coset counts and all character-order projections were checked using exact integer arithmetic (convolution with C_j; no floating roots of unity). Results:

    q    n     L     t    subgroup-cosets checked   nonprincipal orders
    23   22    4     20             3                     3
    101  100   10    88            22                     8
    1009 1008  50    888          299                    29

For q=1009 with common budget e=1/200, |S|=120, t=888; both sharp extremes satisfy the assumptions. The lower measure has target zero and individual high-mode magnitude 1/888. The upper measure has integer numerator 200+C_T, denominator 201600, all numerator weights >=116, and target numerator 1088, i.e. 5.44 times the uniform mass. The same 299 coset and 29 order-projection tests pass exactly. This illustrates both kinds of obstruction.

An exact reproducible Python checker (integer arithmetic) is included below. Lean/lake not installed in current environment; not formally checked.

```python
from math import gcd
def divs(n): return [j for j in range(1,n+1) if n%j==0]
def mobius(n):
    s,p=1,2
    while p*p<=n:
        if n%p==0:
            n//=p; s=-s
            if n%p==0:return 0
        p+=1
    return -s if n>1 else s

def check(n,L,D=None):
    ds=divs(n); T=[d for d in ds if d>L]
    C={d:[sum(j*mobius(d//j) for j in divs(gcd(d,x)))
          for x in range(n)] for d in ds}
    t=sum(C[d][0] for d in T)
    CT=[sum(C[d][x] for d in T) for x in range(n)]
    if D is None:
        w=[t-z for z in CT]; base=t; sign=-1
        assert w[0]==0
    else:
        assert D>=n-t
        w=[D+z for z in CT]; base=D; sign=1
        assert w[0]==D+t
    assert min(w)>=0 and sum(w)==n*base
    cosets=0
    for h in ds:
        if h<=L:
            for a in range(h):
                assert sum(w[a::h])*h==n*base
                cosets+=1
    for d in ds:
        if d>1:
            for x in range(n):
                v=sum(w[y]*C[d][(x-y)%n] for y in range(n))
                assert v==(sign*n*C[d][x] if d>L else 0)
    print(n,L,t,cosets,len(ds)-1,min(w),w[0],n*base)
for n,L in [(22,4),(100,10),(1008,50)]:
    check(n,L)
check(1008,50,200)
```

## First unsupported estimate / gaps

The anonymous release, even if correctly formalized and eventually accepted, has not delivered the specific signed dispersion/correlation estimate needed here. The previous character-norm calculation exposed the cost of one particular gap square; the sharp extremal model above now also obstructs replacing the complete target-residue information with exact low-index multiplicative cosets plus standard individual character estimates. It does not disprove any genuinely stronger joint constraint or arithmetic structure. The first live task remains uniform signed character-error cancellation / joint deficits, not merely an improved individual zero theorem. Nothing establishes positivity in the actual Goldbach/Williamson problem.

## Next action

Search for a structural restriction of actual row residues that rules out these sharp Fourier models, or derive cancellation in R(P,q,N) for the specific products and heights instead of assuming independence. If subsequent audit finds a theorem of uniform additive family dispersion in the external proof, check its quantifiers and conductor dependence against this threshold. No paid calls, reruns, or main modification.
