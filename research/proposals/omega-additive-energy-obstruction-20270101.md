# Lemma Ω: diffuse marked near-BV counterfeit rows with prime-scale additive upper correlations

- PI Idriss Olivier Bado; ChatGPT harmonic/polymath lane, 1 January 2027 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint starting head a27c68268f24ae959efed7bce04871e67c5a2a8f; continuation of 46ca26368eb88c256e42146827393ba6ad19b125, reviewed in 23 UTC coverage. Issue #1 latest 8264629442 and PR #172/#173 do not audit this new result.
- Status: proved extension of a counter-obstruction to a specified artificial-label relaxation, NOT a counterexample with true primes; no pointwise Ω, Wall II or Goldbach closure. Same good-height set as the previous construction. No D/F/high unmarked caps imposed. No paid calls/rerun/main edits; Lean/lake absent.
- Proof inputs: 46ca26368 (actual integer pseudorows, joint marked near-BV, multiplicity accounting, exceptional set), Montgomery–Vaughan 1973 The large sieve Thm 1 (1.4) and §2 (see that source note); elementary CRT and Bonferroni; bounded-differences inequality proved below. For comparison with the genuine prime upper-correlation scale, Kevin Ford, Sieve Methods Lecture Notes, spring 2023, [Theorem 2.5, §2.2.2 pp. 19–20](https://ford126.web.illinois.edu/sieve2023.pdf#page=19), including the proof's CRT multiplicativity and squarefree divisor remainder; take a_i=1, b_i=h_i in its distinct admissible linear forms. Its constants depend only on k, not on h_i. Goldston–Pintz–Yıldırım, Clay Mathematics Proceedings 7, [(21), p.132](https://math.nyu.edu/~tschinke/books/gauss-dirichlet/yildirim.pdf#page=4), contains precisely the singular series with ν_p distinct residue classes and the admissibility criterion; neither their conjectural asymptotic (22) nor any lower bound for prime tuples is used.

## 1. Exact statement and scope

As in 46ca26368 fix 0<eps<=1/3, P prime tending to infinity, L=log P, T=log L, Δ=T^3, z=exp(T^(3/2)), D=floor(P^(.5) exp(-Δ)), m=pi(P)-1. Uniformly for K0 in [5/3,2-eps], X=P^K0. Put a0=K0-1+(2-K0)/25, b0=K0/2-(2-K0)/25 and H=sum_{P^a0<q<=P^b0 prime} 1/q, so H=log(b0/a0)+o(1) is bounded below in terms of eps. The exceptional set of even N in [X,2X] has relative size O_eps(exp(-Δ/3)), exactly as in 46ca26368; discard no extra heights.

For every remaining even N we can construct a SINGLE set A of m distinct odd labels ell in [3,P], gcd(ell,N)=1, with no prime factor <z, each assigned a designated q in the fixed exponent band (a0,b0], such that every N-ell is P-smooth and all conclusions (i)–(iii) of 46ca26368 hold: joint two-prefix near-BV through D simultaneously for every fixed logarithmic saving B, diffuse marked law, all but o(m) labels composite, and
    sum_{sqrt(P)<q<=P prime} log q # {ell∈A:q|(N-ell)} = (K(N)-.5+o_eps(1))P.
In particular it violates every fixed positive margin in Ω in this relaxation.

**New simultaneous conclusions:** fix any k>=2 and distinct integer offsets h_1,...,h_k. By translation take h_1=0. If a tuple can occur then necessarily h_i∈[-P,P]. Let I be any interval of integer starts, clipped to all x with x+h_i∈[3,P], and Y its integer cardinality. Put
    T_A(I,h)=#{x∈I:x+h_i∈A for every i},
    ν_p(h)=#distinct residues h_i (mod p),
    S_k(h)=∏_p (1-ν_p(h)/p)/(1-1/p)^k.
For inadmissible h (ν_p=p for some p), T_A=0 for all sufficiently large P in terms of k. For admissible h,
    T_A(I,h) <= ((2/H)^k+o_{eps,k}(1)) Y S_k(h)/L^k
                   + O_k(sqrt(P L)).                              (1)
The errors are uniform in good N, K0, all offsets and intervals. For every fixed δ>0 and Y>=P^(.5+δ), the last error is absorbed into the o(1) coefficient. In particular, on the full interval,
    T_A(h) <= ((2/log(b0/a0))^k+o_{eps,k}(1)) P S_k(h)/L^k.
One A works for every fixed k in this asymptotic sense. These are upper bounds of the same ORDER and singular-series dependence as classical upper-bound sieve prime tuple estimates, NOT their sharp constants, NOT asymptotics or positive lower bounds. The constants here worsen with the anchor band H.

For e(x)=exp(2πix), all fixed j>=2 also satisfy
    ∫_0^1 |sum_{ell∈A} e(α ell)|^(2j) dα <<_{eps,j} P^(2j-1)/L^(2j).  (2)
Thus even all fixed prime-scale additive upper correlations and sharp-order Fourier energy norms, in addition to the inherited near-BV/factorization conditions, do not imply Ω. This says nothing about an interface including sharper constants or pointwise cancellation on the minor arcs.

## 2. Uniform k-tuple bound on the underlying rough support

Use the same Z={ell∈[3,P]: no prime p<z divides ell}. Fix offsets h, interval I clipped as above. If ν_p=p for some p then p<=k<z eventually, so the count is zero. In the admissible case CRT gives, for any squarefree d supported on primes <z, the number of x∈I lying in the forbidden residue union modulo every p|d:
    Y ρ(d)/d + O(ρ(d)),    ρ(d)=∏_{p|d}ν_p(h).
Absolute constant one suffices in the remainder (each complete residue class count differs from Y/d by <1). Take adjacent even/odd inclusion-exclusion truncations at 2 floor(T²), 2 floor(T²)+1. Since sum_{p<z} ν_p(h)/p <= k sum_{p<z}1/p = O_k(log T), the omitted main elementary symmetric sums have total <= sum_{r>=2 floor(T²)} (O_k(log T))^r/r!, which is O_{k,B}(L^-B) for every fixed B. The finite remainders are bounded by (1+k z)^(2 floor(T²)+1)=P^o(1), uniformly in offsets and I. It follows that
    T_Z(I,h)=Y ∏_{p<z}(1-ν_p(h)/p) + O_{k,B}(Y L^-B+P^o(1)).
Write V(z)=∏_{p<z}(1-1/p) as in 46ca26368. For each fixed k and admissible h, S_k(h) is bounded below by a positive c_k: the finitely many p<=2k each have 1-ν_p/p>=1/p; for p>2k the factors are >=(1-k/p)/(1-1/p)^k=1-O_k(p^-2) with positive lower product. The product converges for each set of distinct offsets because outside the finite prime divisors of ∏_{i<j}(h_i-h_j), ν_p=k. For p>=z>2k the same lower bound gives the tail product >=1-O_k(1/z), uniformly in offsets. Hence
    T_Z(I,h) <= (1+o_k(1)) Y V(z)^k S_k(h)+P^o(1),                 (3)
with no dependence on the offset height in the relative factor: V(z)~e^-γ/log z, so choose fixed B>k+2 above. Any use of the singular series is this elementary finite-sieve computation.

## 3. Joint rounding and correlations

On every good N in the preceding proof the admissible rough labels have possible mark multiplicity b(ell)<=2, total U=Σ b(ell)=(1+o_eps(1)) P V(z)H with a uniform error. The same independent choice among unselected and available marks has individual mark probability p0=m/U=(1+o_eps(1))/(L V(z)H), so membership probability <=2p0<1 eventually. Let A' be this sample before exact-cardinality repair. For each fixed tuple and interval, distinct x+h_i correspond to independent choices; (3) gives
    E T_{A'}(I,h) <= (2p0)^k T_Z(I,h)
      <= ((2/H)^k+o_eps,k(1))Y S_k(h)/L^k + P^o(1).
The extra gcd(ell,N)=1 restriction can only reduce the expectation; no independence between different translates is needed.

Changing a single independent label choice changes T_{A'} by at most k: there are at most k possible x for which that label is one of the tuple entries. Expose all independent choices, and let the Doob martingale be conditional expected tuple count. Each conditional increment has range length at most k by the pointwise Lipschitz bound and independence of unexposed variables. For a random variable supported on a length-k interval, the log MGF of its centered version has second derivative equal to variance under an exponentially tilted law, which is <=k²/4 by comparison with the squared distance to the midpoint. Integrating twice yields <=s²k²/8. Iterating this conditional bound and optimizing Chernoff at s=4t/(Pk²) proves
    Prob(T_{A'}-E T_{A'}>t) <= exp(-2t²/(Pk²)).
Take t=k sqrt((k+3)P L). There are at most (2P+1)^(k-1)(P+2)^2 tuple/interval queries because h_1=0 and clipping makes x∈[3,P]. Union failure probability O_k(P^(-k-5)) tends to zero uniformly. Therefore these bounds for a fixed finite number of k coexist with the prior high-probability events (uniform marked prefix/residue queries, small boundary log mass, few actual primes, near-exact sample size). The existing repair adds or removes at most 3 sqrt((P+1)L) labels preserving their admissible mark property. It changes any tuple count by at most k times this, absorbed by O_k(sqrt(P L)). Inadmissible tuple counts stay zero because all repaired labels belong to Z.

For each fixed r the conjunction over k=2,...,r holds uniformly for all sufficiently large P and all good N, and the fixed-k relative error bounds tend to zero. Choose a deterministic r(P)->∞ sufficiently slowly by diagonalization over these uniform probability and error thresholds. Select one witness of the intersection with the earlier events for that r(P) at each good N. For each fixed k its bounds hold for all large P, and the inherited event estimates, including o(P) boundary error and same near-BV error beating every fixed log power, are unchanged. This proves (1), with no further restriction on good N.

## 4. Fourier energy consequence

For pair offsets h, let C_A(h)=T_A(0,h). C_A(0)=m. For nonzero odd h the pair is inadmissible; for nonzero even h,
    S_2(0,h)=2 C_2 ∏_{p>2,p|h}(p-1)/(p-2),
    C_2=∏_{p>2}(1-1/(p-1)^2)<1.
This follows by evaluating the p=2 and p>2 factors explicitly. Set u_p=((p-1)/(p-2))²-1≥0. Then u_p=O(1/p), and by expanding the finite products over divisors and using floor(P/d)<=P/d,
    Σ_{1<=h<=P} S_2(0,h)^2 <= 4P ∏_{p>2}(1+u_p/p)=O(P).
The product converges since Σp u_p/p<∞. Apply (1) with full I and replace Y by P. The additive error O(sqrt(P L)) is negligible uniformly because S_2≥2 C_2>0 on even h. Thus
    E_+(A)=Σ_{h∈Z} C_A(h)^2
        =m²+2Σ_{1<=h<=P} C_A(h)^2 <<_eps P³/L⁴.
Parseval for a finite exponential polynomial gives the fourth moment exactly E_+(A). For j>=2 bound the other 2j-4 powers of the polynomial pointwise by m^(2j-4) and use m~P/L. This gives (2) for every fixed j. The order P^(2j-1)/L^(2j) cannot be improved to smaller order for any A⊂[3,P] with m~P/L, since at |α|<=1/(12P) the real part of every e(α ell) is >=sqrt(3)/2 and integrating gives a matching constant times m^(2j)/P.

## 5. Finite tests and first lock

Companion script omega-additive-energy-obstruction-20270101.py: 400 exact CRT product and interval-remainder tests on k=2..5 and six small primes; finite rerounding at P=1,000,000, N=10,100,000,006, m=78,497 with 84,838 admissible parity-only labels, 93,465 possible marks. Every selected label has a mark in the genuine exponent band and every reflected cofactor <P, checked by constructing the available mark classes. E_+(A)=50,647,360,263,929, normalized E/(P³/L⁴)=1.8451198082; max nonzero-shift correlation=12,605; 100 independent direct correlations and the full DFT quartic identity checked. Finite P uses weak parity-only roughness and clipped probabilities, NOT the asymptotic assumptions. The finite tests verify identities, not asymptotic concentration. Lean/lake absent.

First open lock: a genuinely prime-specific deterministic high-incidence inequality beyond this strengthened interface (or a sharper numerical cap not enjoyed by these counterfeit rows). This proof neither tests nor asserts the sharp constants of classical prime-tuple bounds, pointwise Fourier estimates, full unmarked high joint distributions, F, D, or Wall II b<=.31. In particular the explicit constants (2/H)^k can be very large. No inference about actual prime rows or Goldbach closure from composite labels.
