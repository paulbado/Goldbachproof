# Mur II — simultaneous saturation-loaded singleton and canonical double grids

- **Author (lane):** ChatGPT arithmetic/combinatorics for PI Idriss Olivier Bado.
- **Date:** 2026-12-31, 22 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head eab90cc8ff5180882229069dbbe63dde3eb07641. Issue #1 latest 8264629442 and Claude #172/#173 read.
- **Task ID:** issue #1 / saturation-coupled grid mass, not generic grid rarity.
- **Status:** proved conditional necessary mass and exact unconditional ordinary-height means/upper bounds; does not establish F, pointwise contradiction, Ω, global Mur II or Goldbach.
- **Dependencies:** 58821bd (six defects and Xi triple envelope, CONDITIONAL on F); 243a8f8 (canonical double-grid cohort); dc9c6b7 and a8d9020 (harmonic top12 shape domination/residual loss); 8decefdf and eab90cc8 (generic growing-grid obstructions, not contradicted); 3a45182 (ordinary short-window singleton field means); ordinary PNT/Mertens. No new distribution theorem for shifted primes. Bharadwaj–Rodgers arXiv:2402.11884v4 §§1.1, Eq.(7), reopened: only reference PD(1) law; Kővári–Sós–Turán, Colloq Math 3 (1954), 50–57, primary https://real.mtak.hu/110431/1/cm3110.pdf (scanned, elementary rectangular inequality rederived in 8decefdf). Guth–Maynard arXiv:2405.20552v2 Cor.1.4, §13.2 reopened; inherited 3a45182 field means use ORDINARY prime counts only, not AP extension. No paid API/rerun/main edits.

## Statement

Assume narrow saturation along genuine rows n=N−ell, m=pi(P)−1, Es>=K−.5−o(1), b=Pr(j>=2)<=.31+o(1), j=# DISTINCT high primes sqrt(P)<q<=P, K=log_P N. Under the inherited certified-conditional F, cofactor and Xi inputs of 58821bd, limiting K<1.6687, common six-defect budget <.001333 and exact triple fraction c<=.2062+[.209/(3*.5923−1.6687)](K−5/3). Put L=log P, r=s=floor(L^(1/3)), k=rs, B0=ceil(L³), A0=ceil(L^(s+1)(log L)^s).

**D grids:** exact-double canonical rows and cuts of 243a8f8, with W=.147, w0=.0004, gamma=4e−22, d<=P^alpha, alpha=.003675, all 12 marks >P^gamma, q'<=P^T. The refined F-bound gives the following strictly necessary mass, all of which, up to o(m), is covered by edge-disjoint genuine growing grids of the same d, q' columns and left a=q*M (M canonical top12 marks).

| T | saturation fraction > | unconditional mean upper over even N in [P^K,2P^K+P] | repeated shape exponent |
|---:|---:|---:|---:|
| .945 | .04854 | .03515+o(1) | .051325 |
| .950 | .05743 | .03636+o(1) | .046325 |
| .995 | .08409 | .04735+o(1) | .001325 |

The earlier generic positive-density construction eab90cc8 reaches .03 at T=.945, exceeding the OLD .01090 threshold but not this new F-conditioned .04854 threshold. We do not assert that no ordinary height exceeds .04854. No generic fixed-shape rarity is revived.

**S grids:** actual exact singletons with unique high prime q in (P^a,P^T], write n=q*v and take the vertices (v,q). Every v is sqrt(P)-smooth and admits a canonical split v=de with BOTH d,e in [P^(5/3−T−.5−o(1)),P^.5]. Except o(m) rows with square v, the two factors differ; across distinct left vertices *all* these large integer factors are distinct, indeed cannot divide two different left vertices because their difference is <=A0=P^o(1). Each S grid has all labels prime and distinct and contains r genuinely distinct pairs of middle-sized smooth factors, constant across each row.

| (a,T) | saturation fraction > | unconditional ordinary mean upper | repeated shape exponent |
|---|---:|---:|---:|
| (.95,.98) | .21499 | .02057+o(1) | .020 |
| (.955,.99) | .26705 | .02420+o(1) | .010 |
| (.958,.995) | .28893 | .02570+o(1) | .005 |
| (.96,.999) | .30937 | .02718+o(1) | .001 |

All recurrence exponents c in both tables strengthen to explicit shape multiplicity >= P^c exp(-(1+o(1)) k log L), with the same improved A0 and actual prime right clusters of width <=B0. This lowers the earlier saturation shape-entropy coefficient 2 to 1. The S and D row sets are disjoint (different j); they occur at SAME saturated height for any chosen row of each table. In particular last rows give >.39346 of the prime labels covered by the two types simultaneously. For each type a separate recurrent shape is guaranteed; no assertion that the shapes share columns or anchors. Nested rows within each table are NOT added. The disjoint union's ordinary long-block mean <.07453+o(1). The gap is a joint grid-mass target, not a pointwise result, and not a stronger exceptional fraction than the existing purely weighted singleton .084 cut.

## Proof / derivation

### 1. Use the same common six-defect budget to increase the D loading
The 243a8f8 derivation with z=.9241 used Δ_H=.001853 and c0=.2085. Substitute the F-conditional values z=.92, Δ_F=.001333, c0=.2062, slope .209/(3*.5923−1.6687). With g=min(W−u,T−z), u=.072, and H0=2log((.5−w0)/(.5−W)), inherited harmonic upper measure and shape-tail calculation give

 Q_D >= b−c−2log(.5/.4996)− Δ_F(K,b)/g − H0 F12(.025) − .00001138688 − H0*8192*10^(−9),

where F12(.025)=1−.025 Σ_{j=0}^{11}log(40)^j/j!. All excluded cofactor events are bounded by the established arbitrary-subset harmonic upper, not an actual-row PD assumption. The two residual/part-small losses are as in a8d9020 and 243a8f8. As in 58821bd, ∂_b Δ_F=K−u−z>g, ∂_K Δ_F<=−.665. Since .665/g>triple slope, substitution of the affine c bound makes the RHS decreasing in b and increasing in K. Evaluate jointly at b=.31,K=5/3, not independently worst endpoints. The exact certificates below establish the three strict bounds.

### 2. Actual singleton loading and split
For a>z, τ_single([a,T])>=∫_a^T 12dt/[t(6−K−3t)]−(D_cap+D_H)/(a−z), since this is the missing weighted capacity of singletons on [z,1]. Monotonicity in K and Δ_F<.001333 bound below by 12/(6−5/3) log[(T/a)(6−5/3−3a)/(6−5/3−3T)]−.001333/(a−z). For every qualifying row v<=P^(1.6687−a+o(1))<P^.75, v>=P^(5/3−T−o(1)). The prime q cannot repeat, and v<P, hence exact singleton implies every factor prime of v<=sqrt(P). Apply greedy divisor split of 58821bd §4: either one prime lies in [v/P^.5,P^.5], or multiply prime factors until first reaching v/P^.5. The latter product is <(v/P^.5)^2<=P^.5 since v<P^.75. Choose smallest such divisor, e=v/d. Squares v cost o(m): over each right dyad q~R, v comparable N/R, at most O(sqrt(N/R)) square candidates and each has at most 1+P R/N values of q with N−qv in [3,P], so O(sqrt(N/R)+P sqrt(R/N)), both exponent <1 uniformly, summed O(L) dyads. (No primality required here.)

### 3. Uniform packing, improved shape entropy
In a q right dyad R, and a right bin of diameter B0, possible left integers lie within an interval of length <=U+NB0/(dR²)+O(1)<=2U+O(1), U=P/(dR), d=1 for S. D case R≫P^((K−W)/2), S case R>=P^a/2; thus N B0/(PR)=o(1) uniformly. In both cases U grows by a positive fixed power of P by table. Left partition into A0-width subbins. Let A_j be number of candidate left integers in j; total O(U/L) for D by P^gamma-rough large sieve (eab90cc8 §4) and O(U) for S without roughness. The elementary K_{r,s}-free bound e<=2s A_j+2(r−1)^(1/s) B' A_j^(1−1/s) follows by counting common s-subsets of right neighbors and Hölder, exactly as in 8decefdf §3. Greedy removal gives this bound for leftover edges per box. Hölder over O(U/A0) left boxes and sum over O(R/B0) right bins and O(R/L) actual right primes gives for S the dyad total O(s P/B0 + (r−1)^(1/s) P/(A0^(1/s)L)); sum O(L) dyads to get O(s PL/B0 + (r−1)^(1/s) P/A0^(1/s))=o(m). For D the rough count supplies the additional log divisors, sum harmonic over d<=P^alpha and O(L) dyads as in arith19: leftover O(s PL/B0+(r−1)^(1/s) P L^(1/s)/A0^(1/s))=o(m) with the SAME A0; indeed A0^(1/s)>=L^(1+1/s)log L. This is why the previous coefficient 2 is unnecessary.

In S, by uniqueness n=qv, distinct edges imply distinct labels; left offsets <=A0 and the split factors each exceed P^(5/3−T−.5−o(1))>>A0, so any factor repeated between left vertices would divide their nonzero difference and is impossible. In D the canonical factorization gives the same uniqueness (and distinct high left prime because left differences <sqrt P). In each grid gcd(N,d prod q_j)=1: otherwise one shared prime divides all labels of a column or entire grid, contradicting distinctness. No fixed-template counts across different N.

Number of packed grids ≫m/k. The inventory of patterns <=O(P^(T+alpha) (B0+1)^(s−1)(A0+1)^(r−1)), alpha=0 for S. Same right cluster and left offsets plus d determine template; anchor determines all edges. Repeated anchors are impossible under edge-disjointness. Since log(B0) O(s)=o(k log L), and (r−1)log(A0+1)=(1+o(1))k log L, pigeonhole yields stated recurrence including coefficient 1.

### 4. Unconditional ordinary mean upper (D)
Fix K∈[5/3,1.6687], X=P^K, N∈[X,2X+P], with even N. Enlarge to all odd products n=qr v in [X−P,2X+P], sqrt(P)<q<r<=P^T, .0004<=log_P v<=.147. Their n are distinct across pairs because v<P^.147<sqrt(P). Ignore all marks and residual cuts, so this majorizes genuine D rows. For each pair the number of odd v with n in this interval is <=(X+2P)/(2qr)+O(1). Only pairs with qr<=(2X+P)P^(−.0004) can appear, and # even ALL positive integer pairs ab<=Y is <=Y(1+log Y), making the aggregate O(1) error o(X), uniformly. Also log_P(qr) in [K−W−o(1),K−w0+o(1)]. Reverse translating by each odd-prime label ell<=P gives mean D fraction <= count(n)/#even heights, since each n contributes at most m height-label pairs. Reciprocal Mertens and fixed mesh bracketing give limiting upper

 ∫_{K−W}^{K−w0} [1/s] log(T/(s−T)) ds.

Here s>K−W>T+.5, s<2T throughout, and q exponent ranges from s−T to s/2; integrate dt/(t(s−t)) for longer factor t from s/2 to T. The integrand decreases in s for this positive log range, so upper bound maximized at K=5/3. Certificates below use left Riemann rectangles and rigorous log upper bounds, not empirical heights. This gives ordinary-height upper bounds for ALL grids, not upper at a particular height.

For S, extend 3a45182 §§1–4 or just elementary large-block product count with smooth odd cofactor v: cumulative count up to x in this range is x/2*(1−log(2 log_P x))+O(x/L), since x<P and at most one prime >sqrt P divides each v. PNT/Mertens and Stieltjes partial summation over q give ordinary mean <=∫_a^T [1−log(2(K−t))]/t dt+o(1), decreasing in K. For elementary block averaging, n=qv in [X−P,2X+P] implies log_P v=K−t+O(1/L), with q prime, independent of v. Subtract two cumulative counts v<=(2X+P)/q and v<(X−P)/q; resulting main per q equals X/(2q) [1−log(2(K−t))]+O(X/(qL)), uniformly. Sum by reciprocal Mertens, reverse translate as for D. Thus no extra analytic dependency in ordinary means. The integrand increases in t on the rectangle, allowing right Riemann upper at K0. Both upper means for union simply add since row types disjoint.

## First unsupported estimate / gaps
F and inherited harmonic/angle capacities remain explicit dependencies in the saturation loading step, including source audit issues identified by Claude #172/#173. No uniform upper on the joint *actual mass* of these genuinely disjoint types at one height. The unconditional mean upper cannot exclude rare heights and must not be interpreted as a pointwise cap. The generic fixed-shape recurrence obstruction of 8decefdf/eab90cc8 remains intact; this note only increases the saturation-conditioned load and adds an independent disjoint S type. Lean/lake unavailable. No effectivity. Next focus: simultaneous upper of genuine S- and D-grid masses or conditional lower constraint tying the occurrence of S smooth denominator grids to D canonical grids at SAME N (cross-height ordinary averaging insufficient).

## Quantitative verification
Executed Python exact rational certificates below. Decimal outputs: D loads .04854406309031427, .057430729756980936, .08409072975698094, D means upper .03513934913361067, .03634342672518178, .04733476419026481. S loads .21499772217547738, .267052755816452, .28893602801666685, .30937206491852365; S mean upper .02055531770220255, .024183508536077276, .025679912476397174,.027158822048102257. Comparisons use rational assertions. Additional direct factor scans: 150 reproducibly sampled even heights over P=101,503,1009,2003,5003, 37,800 occupied prime-label rows, 877 selected singletons, 377 distinct-left pairs with difference smaller than both canonical split factors. Checked smoothness, greedy split existence, disjoint D/S labels and non-repetition of split factors across these close distinct left vertices; no counterexample. Algebraic geometry and KST bound not Lean-formalized. Numeric code is not a test of inherited F or prime theorems.

```python
from fractions import Fraction as Q
from math import factorial,ceil
def logb(x,n=120):
    if x<1:
        lo,hi=logb(1/x,n);return -hi,-lo
    # Reduce recursively to [1,2] for speed, rigorous bounds.
    if x>2:
        l,h=logb(x/2,n);a,b=logb(Q(2),n);return l+a,h+b
    z=(x-1)/(x+1);s=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return s,s+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
K0=Q(5,3); K1=Q('1.6687');u=Q('.072');z=Q('.92');W=Q('.147');w0=Q('.0004');D=Q('.001333')
Mb=2*logb((Q('.5')-w0)/(Q('.5')-W))[1]
p=1-Q('.025')*sum((logb(Q(40))[0]**j/factorial(j) for j in range(12)),Q(0))
assert Mb<Q('.695')
for T,claim,ref in [('0.945','.04854','.03515'),('0.950','.05743','.03636'),('0.995','.08409','.04735')]:
 T=Q(T);g=min(W-u,T-z)
 assert 1-(K0-u-z)/g<0 and Q('.665')/g>Q('.209')/(3*Q('.5923')-K1)
 low=Q('.31')-Q('.2062')-2*logb(Q('.5')/(Q('.5')-w0))[1]-D/g-Mb*p-Q('.00001138688')-Mb*Q(8192,10**9)
 assert low>Q(claim)
 assert K0-W>T+Q('.5')
 # monotone integrand decreasing, left Riemann upper
 a,b=K0-W,K0-w0; n=400; scale=10**12
 ub=(b-a)*Q(sum(ceil(scale*logb(T/(a+i*(b-a)/n-T),12)[1]/(a+i*(b-a)/n)) for i in range(n)),n*scale)
 print('double',float(T),float(low),float(ub))
 assert ub<Q(ref)
for a,T,claim,ref in [('0.95','.98','.21499','.02057'),('.955','.99','.26705','.02420'),('.958','.995','.28893','.02570'),('.96','.999','.30937','.02718')]:
 a,T=Q(a),Q(T);A=6-K0
 M=12/A*logb((T/a)*(A-3*a)/(A-3*T))[0]-D/(a-z)
 assert M>Q(claim)
 n=400;scale=10**12
 Ub=(T-a)*Q(sum(ceil(scale*(1-logb(2*(K0-a-i*(T-a)/n),12)[0])/(a+i*(T-a)/n)) for i in range(1,n+1)),n*scale)
 print('single',float(a),float(T),float(M),float(Ub))
 assert Ub<Q(ref)
 assert K1-a<Q('.75') and K0-T-Q('.5')>0
```
