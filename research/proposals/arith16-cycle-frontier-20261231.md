# Mur II — a saturation-specific marked cycle frontier and a generic obstruction at length 20

- **Author/lane:** ChatGPT arithmetic/combinatorics, independent of paid sprint, for PI Idriss Olivier Bado.
- **Date/source:** 2026-12-31, 16 UTC; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`; #121 snapshot `c43600395087f21254bcc711aefcc5a933032937`. Extend `85f8ebc55805f4b9f82df7ca7da02d8a339fd877` (retained common deficit), `6ef345dd2d10c642c952410ca54b76bacb535e50` (Iwaniec angular bound), `6fbbfa2` (marked doubles/girth), `1612df5d548ba27daa2077bec531e3f1c6f3cae1` (generic rarity refuted).
- **Status:** uniform necessary conditions in narrow-b near saturation, conditional on the inherited analytic estimates; elementary generic counter-obstruction to the weakest row of the new frontier. No proof of upper bounds on stronger cohorts, no Ω or Mur II closure. No change to main/workflow, no paid API or rerun.

## Statement

Use odd-prime labels ell≤P, P→∞ prime, even N, m=π(P)−1, K=log_P N in [5/3,1.68]. D is the product of all distinct high primes q in (sqrt P,P] dividing n=N−ell. Let S=log_P D, v=n/D, w=log_P v, b=fraction with ≥2 high factors, c=fraction with exactly 3. Under saturation E S≥K−.5−o(1) and limsup b≤.31, joint-shape result 85f8ebc entails all limiting K<1.67. Put L=.0004. For fixed k≥3, W,T define the genuine marked double cohort Q(k,W,T) of rows with exactly two high factors q<r, L≤w≤W, r≤P^T, largest prime divisor p=P⁺(v)>v^(1/k). This largest mark is unique by value even if repeated. Assign each row to the simple bipartite graph edge (qp,r) with residual d=v/p. A balanced cycle means equality of the alternating products of the integer residuals d; equivalently equality of the two alternating products of N−ell.

For each row of this table, the liminf fraction of Q that belongs to **an edge-disjoint union of balanced cycles of lengths ≤2j** (normalized by m, not |Q|) is strictly larger than the stated certified lower. All cutoffs are rational; no sum of nested bounds is permitted.

| j | k | W | T | lower mass | strictly positive balance exponent gap | exponent for leftover edges |
|---:|---:|---:|---:|---:|---:|---:|
|6|5|.138|.9901|.070|.0042666|.9856667|
|7|5|.118|.9701|.058|.0058666|.9542858|
|8|4|.110|.9621|.044|.0066666|.94625|
|9|3|.110|.9621|.026|.0066666|.9277778|
|10|3|.099|.9511|.009|.0066666|.92345|

The first row yields >7% marked short exact doubles in balanced cycles of length ≤12, versus >.004 from the earlier k=3, W=.145 argument. The mark is weaker (p>v^(1/5), not v^(1/3)), and residual exponent .1104 is larger than .09667, but both satisfy the ≤12 integrality test. The new estimate is not an extrapolation of the generic cap refuted at 1612df5. It derives from the substantially stronger triple angular budget (new source) and a finite-order harmonic shape calculation. The j=10 row is independently subjected to a generic counter-obstruction below. All rows are outside the old I strip [1.295,1.414] since S≥K−W−o(1); for the first row we do not require the stronger min high exponent >9/16.

## 1. Common deficit with improved triple cap

Write u=.072,z=.9241,h=.5. In a limiting saturation point at b≤.31, inherited common cofactor measure μ on multi rows has reference ν(dw)=2 dw/(h−w) on w<h. Let D_w=∫_{0≤w≤u}(u−w)(ν−μ), D_tail=∫_{w>u}(w−u)dμ, D_H=E1_multi Σ_high(t−z)_+, t=log_P q. These are nonnegative, and
    D_w+D_tail+D_H≤Δ(K,b)
    Δ=z(1−b)+(K−u)b+M(u)+G_K(z)−(K−h),
    M=2u−2(h−u)log(h/(h−u)),
    G_K=∫_z^1 12(t−z)/[t(5−K−2t)]dt.
Source 85f8ebc certifies Δ(5/3,.31)<.001853; derivative in K≤−.668 and derivative in b=K−u−z. This step uses canonical full-distinct cofactor, ordinary switched BV for arbitrary subsets and H++; no new analyticity claimed here.

The individual Iwaniec incidence input audited in 6ef345dd gives density bound 8/[t(6−7t)] on .5<t<a=.59413. (H. Iwaniec, *On the Brun–Titchmarsh theorem*, JMSJ 34 (1982) pp.95–123, [DOI and primary PDF](https://doi.org/10.2969/jmsj/03410095), §3 Thms 5–6, p.105; see that commit for moving-residue hypothesis audit, not an averaged-modulus theorem.) Each triple pays angular debit ≥3a−K+w. Filling its short cofactor capacity from w=0 gives cost ≥c/2−1+exp(−c/2). Thus
    (3a−K)c+c/2−1+exp(−c/2)≤U,
    U=8[(a/6)log(2a)+(1/7−a/6)log((6−7a)/(5/2))].
Exact rational enclosures below show c_max(5/3)<.2085, c_max(1.67)<.213. Since the left derivative in c is ≥3a−K>0, this implies c≤.2085+[.213/(3a−1.67)](K−5/3): compare the two endpoint-height left expressions at the same c and use the derivative lower bound. No separate triple fraction is deducted from two incompatible measures.

## 2. New higher-order harmonic shape exclusion

On fixed compact positive w intervals, the reference harmonic factor insertion of 37d1b130 gives factorial density of distinct primes with exponents t_i≥L/k, conditional on w, equal to 1_{Σt_i≤w} Π(dt_i/t_i). This follows by inserting the product into v and applying the uniform cumulative reference log estimate to the remaining factor, then reciprocal Mertens. For any fixed k only finitely many insertion orders are needed; the bounded total reciprocal mass, uniform O((1+log log P)^3/log P) and the missing primes dividing N (reciprocal mass O(log P P^(−L/k))) give uniform error. Even repeated powers of a marked prime do not invalidate insertion of distinct prime values. Diagonal prime reciprocal squares are o(1); boundary hyperplanes are null. This is NOT a probability assertion for actual labels.

For the smooth condition P⁺(v)≤v^(1/k), inclusion-exclusion terminates at k−1 distinct primes above v^(1/k). Rescaling t by w, the conditional reference mass of the condition is exactly the probability ρ(k) that the largest PD(1) component is ≤1/k, since these are the factorial densities in Bharadwaj–Rodgers, [arXiv:2402.11884v4](https://arxiv.org/html/2402.11884v4), Eq.(7) after Remark 9. Their Theorem 7 requires level one for actual arithmetic sequences and is NOT used. The PD stick decomposition (first U uniform on [0,1], independent normalized residual PD) yields ρ(y)=1/y ∫_{y−1}^y ρ(t)dt for y≥1. Indeed the first piece must be ≤1/y; integrate the residual condition ρ(y(1−U)) over U∈[0,1/y]. The function decreases, so ρ(k)≤ρ(k−1)/k. Using the exact third-band expression ρ(3)=1−log 3+∫_2^3 log(t−1)/t dt, an increasing-integrand right Riemann upper certifies ρ(3)<.049. Hence ρ(k)≤.049·6/k! for k≥3 (in particular .01225 and .00245 for k=4,5). The arbitrary-subset switched sieve transfers only an upper bound on actual smooth cofactors:
    μ(L≤w≤W,P⁺(v)≤v^(1/k)) ≤ [.049·6/k!]·2log((.5−L)/(.5−W)).
All this holds for fixed k,W and uniformly along subsequences; no large-k limit or finite effective P0 required.

Now g=min(W−u,T−z)>0. Exclude from multi rows the triple fraction c, w<L (at cost ν([0,L])), w>W or max high>T (at combined deficit cost ≤(D_tail+D_H)/g), and the smooth condition on [L,W]. This yields exactly
    Q ≥ b−c−2log(.5/(.5−L))−(.049·6/k!)2log((.5−L)/(.5−W))−Δ(K,b)/g.       (*)
Use T=z+W−u as in table. The right side with c replaced by its affine upper envelope decreases in b since derivative 1−(K−u−z)/g<0, and increases in K since .668/g−.213/(3a−1.67)>0. Therefore evaluate at b=.31, K=5/3 using Δ=.001853; *not* by combining the separately worst b,K,c. Rational checks give lower .0702450006, .0583016538, .0450685063, .0268654199, .0097247876 respectively.

## 3. Balanced cycle packing on these genuine rows

Because w>0 and p largest, d<v^(1−1/k)≤P^((1−1/k)W). q<r, log_P(qp)≤(K+w)/2≤(K+W)/2. A left vertex qp uniquely encodes (q,p) since q>sqrt P, p≤P^W. For given endpoints qp,r, their product≥qr≥P^(K−W−o(1))>P, so there is at most one d with qprd in (N−P,N); the graph is simple with unique row label per edge.

For a 2i-cycle, i≤j, alternating qr*p products cancel. The ratio of alternating products of residuals equals the ratio of alternating products of (N−ell); its distance from 1 is ≤2i P/N for large P (fixed i). Multiplying by the denominator product of residuals bounds their integer product difference by 2i P^(1−K+i(1−1/k)W). The table certifies K0−1−j(1−1/k)W>0. Thus all these cycles are balanced for sufficiently large P, uniformly on this height band.

Partition right values r into dyadic bins (O(log P)). In each bin with lower endpoint R the numbers of available left and right vertices A,B obey AB≪N, A≤P^((K+W)/2). Greedily remove all cycles of length ≤2j. The remaining graph has girth>2j. If e edges remain, discard vertices of degree <e/(2A) on the left or <e/(2B) on the right iteratively (use strict inequality; total deleted edges <e). For e≤4 max(A,B) the bound is already o(m) after summing bins since A≤P^((K+W)/2), B≤P^T. Otherwise use min degree−1 at least e/(4A) or e/(4B). Nonbacktracking j-paths from a fixed left vertex are simple and end at distinct vertices, since two paths to the same endpoint would form a cycle of length ≤2j. If j even, e≤4 sqrt(AB) A^(1/j); if j odd, e≤4(AB)^((j+1)/(2j)). (Count alternating branches, including first step.) These give table leftover power η<1; also A or B exponents <1. Summing O(log P) bins is o(m) by PNT. Removed cycles are edge-disjoint by construction, and use ≤2j edges each, all balanced. Hence the normalized cycle-covered mass has the same liminf lower as (*).

## 4. Actual generic obstruction to small mass for j=10

This row is not a valid unconditional rarity target. Extend the exact averaging construction 1612df5 to the new narrower cut W=.099,T=.9511, k=3. Let X=P^(5/3); average even N on [X,2X]. Select q<r in fixed disjoint exponent cells (i/200,(i+1)/200], (j/200,(j+1)/200] with i≥100,j>i, (i+j)/200≥1.57,(i+j+2)/200≤1.665 and (j+1)/200≤.95. These strict cuts ensure w∈[.0004,.099] for n=qrv in [X,2X−P−1] at large P. For each pair take odd v in that interval with p prime in [(X/(qr))^.51,(X/(qr))^.99]. Such p|v is >sqrt(v) (uniformly since X/(qr)≥P^(1/600)), unique and therefore counted once. Count odd multiples for each p by ordinary integer interval counting: per pair main (X/(2qr))∑1/p with total O((X/(qr))^.99)=o(X/(qr)) error uniformly, main reciprocal sum tending to log(199/101)>.66. n has exactly two distinct high factors since v<P^.099; distinct pairs give distinct n. For every odd label ell, N=n+ell lies in the averaging range, even; double counting yields average Q(3,.099,.9511) fraction at least .66 times the reciprocal q,r sum over cells. The 504-cell rational lower Riemann sum Σ 1/((i+1)(j+1)) over cells times .66 exceeds .0128. Thus some N has >.0128−o(1) mass, almost all cycle-covered by §3 (K differs from 5/3 by O(1/log P), harmless to the uniform fixed gaps). The desired unconditional <.009 rarity estimate is false. This averaging does NOT imply saturation or b≤.31. The j=6–9 stronger targets remain unproved; the old generic averaging at 1612df5 does not by itself refute these stricter parameters/fractions.

## Verification / first remaining lock

The exact rational code below rechecks angular endpoints, bounds ρ(3) by right rectangles and log series, verifies frontier monotonicity and exponents, and checks 89,997 finite strict-mark inclusion-exclusion identities (all 2≤v≤30000, k=3,4,5). It certifies the 504-cell generic lower. Lean/lake unavailable. These finite checks do not replace any asymptotic distribution proof. Main unchanged; latest campaign metadata is handled separately by coordinator. No paid call or rerun.

**First lock:** bound the actual saturation-conditional cycle-covered cohort in rows j=6–9 below its certified lower; either a joint deficit involving exact high products and short marked cofactors, or arithmetic bound on balanced cycles on these stricter geometries. A universal rarity target unadjusted for the shape-specific generic obstruction is forbidden for j=10. Even an exclusion of the narrow b≤.31 branch leaves b>.31 saturation open. No Goldbach conclusion.

### Reproducible exact computation

```python
from fractions import Fraction as Q
from math import ceil,factorial,prod,isqrt
from itertools import combinations
from random import Random

def log_bounds(x,n=20):
    assert x>0
    if x<1:
        l,h=log_bounds(1/x,n);return -h,-l
    z=(x-1)/(x+1)
    l=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return l,l+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))

def upper_log(c,x):
    l,h=log_bounds(x);return c*(h if c>=0 else l)
def exp_lower(x):
    return sum(((-x)**j/factorial(j) for j in range(14)),Q(0))

# Recheck the newer angular triple cap at both endpoints.
K0,K1,A=Q(5,3),Q('1.67'),Q('.59413')
U=8*(upper_log(A/6,2*A)+upper_log(Q(1,7)-A/6,(6-7*A)/Q('2.5')))
c0,c1=Q('.2085'),Q('.213')
for K,c in ((K0,c0),(K1,c1)):
    assert (3*A-K)*c+c/2-1+exp_lower(c/2)>U
slope=c1/(3*A-K1)
# Check Dickman reference third band with exact increasing right sum.
n=1000;scale=10**12
I_hi=Q(sum(ceil(scale*log_bounds(1+Q(i,n))[1]/(2+Q(i,n))) for i in range(1,n+1)),n*scale)
rho3=1-log_bounds(Q(3))[0]+I_hi
assert rho3<Q('.049')
# Shared deficit monotonicity and upper bound inherited from 85f8ebc.
b0,u,z,lo=map(Q,('.31','.072','.9241','.0004'))
assert Q(12)*(1-z)**2/(2*z*(5-Q('1.68')-2)**2)<Q('.022')
rows=[(6,5,'.138','.070'),(7,5,'.118','.058'),(8,4,'.110','.044'),(9,3,'.110','.026'),(10,3,'.099','.009')]
for j,k,w,claim in rows:
    W=Q(w);T=z+W-u;g=W-u
    assert 1-(K0-u-z)/g<0 and Q('.668')/g-slope>0
    U_smooth=Q('.049')*factorial(3)/factorial(k)*2*log_bounds((Q('.5')-lo)/(Q('.5')-W))[1]
    qlo=b0-c0-2*log_bounds(Q('.5')/(Q('.5')-lo))[1]-U_smooth-Q('.001853')/g
    margin=K0-1-j*(1-Q(1,k))*W
    Lexp=(K1+W)/2
    eta=K1/2+Lexp/j if j%2==0 else K1*Q(j+1,2*j)
    assert qlo>Q(claim),(j,float(qlo))
    assert margin>0 and eta<1 and K0-W-T>Q(1,2)
    print('j,k,W,T,cohort lower,balanced margin,Moore exponent:',j,k,float(W),float(T),float(qlo),float(margin),float(eta))

# Exact finite identities for strict largest-prime cuts: distinct marked
# factors above v^(1/k) occur at most k-1 times; equality included in smooth.
def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(n+1) if s[i]]
ps=primes(30000);checks=0
for v in range(2,30001):
    x=v;fac=[]
    for p in ps:
        if p*p>x:break
        if x%p==0:
            fac.append(p)
            while x%p==0:x//=p
    if x>1:fac.append(x)
    for k in (3,4,5):
        marks=[p for p in fac if p**k>v]
        assert len(marks)<k
        ie=sum((-1)**r*len(list(combinations(marks,r))) for r in range(k))
        assert ie==(max(fac)**k<=v)
        if marks:assert (v//max(fac))**k<v**(k-1)
        checks+=1
print('strict mark inclusion-exclusion and residual tests',checks)
# Generic arithmetic obstruction for j=10: same elementary odd-integer
# averaging construction as 1612df5, but here a smaller strict subfield.
D=200
cells=[(i,j) for i in range(100,200) for j in range(i+1,200)
       if Q(i+j,D)>=Q('1.57') and Q(i+j+2,D)<=Q('1.665') and Q(j+1,D)<=Q('.95')]
geom=sum((Q(1,(i+1)*(j+1)) for i,j in cells),Q(0))
assert len(cells)==504 and geom*Q('.66')>Q('.0128')
assert log_bounds(Q(199,101))[0]>Q('.66')
print('j10 generic lower',float(geom*Q('.66')))

```
