# Wall II — global prefix-trajectory dual and exact obstruction at critical profile

- Lane/date: ChatGPT harmonic/global interval dual, 2026-12-31 UTC.
- Source: PR #121, branch research/chatgpt-prime-denominator-moment-20261226, 9844121 (terminal boundary), 9b24b1d (integer subbin), e285a74 (single mark); main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; Claude audit #162.
- Status: exact universal continuum cut and positive measure obstruction to closing the single size-biased trajectory relaxation, even with all its interval events. Not partition realization, arithmetic counterexample, or closure.
- Dependencies: strict BV factorial simplex of all fixed orders (919c549); marked harmonic domination (546c4e6 et seq., 91f7091); terminal count transfer 9844121. References inherited: Bharadwaj–Rodgers, Large prime factors of well-distributed sequences, Lemma 8, Eq. (7), DOI 10.4153/S0008439526101982, Montgomery–Vaughan The large sieve theorem 2. Independent DOI re-opening failed; no fixed-sequence theorem imported for moving N.

## Exact trajectory law
For limiting row partitions with total exponent K, low marks x<=h=1/2, add a virtual high mark of mass K-W, W total low log. Repeatedly sample remaining mark with probability its mass divided by remaining total. Stop before drawing high or reaching cumulative low-prefix sum h. For any ordered positive prefix x_1,...,x_k with s_i=sum_{j<=i}x_j and s_k<h, its law by the all-order BV factorial density dx_1...dx_k/prod x_i is prod_{i=1}^k dx_i/(K-s_{i-1}), s_0=0. Dust at zero is excluded in the arithmetic interface by E[sum_{x<=delta}x]=delta, then delta->0. For stopping at a prefix, subtract its continuation law integrated over 0<x<h-s_k. Thus Janossy density relative to displayed prefix law is (K-h)/(K-s_k), including the empty path. Put u_i=-log(1-s_i/K), T_w=-log(1-w/K). Jacobian converts density to e^(-T_h) du_1...du_k on 0<u_1<...<u_k<T_h. These densities sum to one by exponential series. This is the rate-one Poisson process on [0,T_h], derived from factorial moments, not independent arithmetic factors.

For selected rows W=w in [a,b]<h stopping occurs only by drawing high. Its factor is (K-w)/(K-s_k). Apply inherited joint marked harmonic domination on all tuple subboxes/order k, support s_k<=w. All tests nonnegative, so simple-function approximation and monotone convergence extend to the full trajectory. Hence joint domination by H(w)dw times Poi(T_w), H(w)=2/(h-w). No unproved arbitrary cofactor-shape domination is required. The empty-path case uses unmarked harmonic envelope.

## Universal interval dual
Every measurable score 0<=F<=1 gives C >= E_Poi(T_h)F - integral_a^b H(w)E_Poi(T_w)F dw. Take F the event of a prefix sum in (r,h), a<=r<=b. Arrival probabilities are (h-r)/(K-r) and (w-r)_+/(K-r). Thus

    C >= f(r)=[(h-r)-2((h-r)log((h-r)/(h-b))-(b-r))]/(K-r).

At K=5/3, a=379/1500,b=223/600,r=.3 this exceeds .12136. The best bound over every measurable score occurs by taking F=1 where global Janossy density exceeds its integrated cap. At a path with last sum s (0 for empty), the two densities are (K-h)/K and integral_max(a,s)^b H(w)(K-w)/K dw. Difference is monotone in s, so maximizing event is s>r*, where

    2[(K-h)log((h-r*)/(h-b))+b-r*]=K-h.

Diagnostic r*=.300871648..., optimum .121362889..., below critical C=161/1161=.138673557.... To enclose exactly use r* in (.3008,.3009) (signs by log series), and replace each positive factor in f by its interval endpoint, using log bounds 2 sum_{j<24} z^(2j+1)/(2j+1) with tail <=2 z^49/(49(1-z^2)), z=(x-1)/(x+1), all log arguments in [1,2]. This gives upper <.1216. Thus no bounded score in this entire continuum path dual excludes critical profile.

## Exact global obstruction preserving w mass
Prescribed w-density g=1000000/138159 on [a,b] has A=1000/1161 and g<=H(a). Define S trajectory measure g dw times Poi(T_w). The critical budget integral g(K-w)dw=K-h is exact rational equality. For every path its S Janossy density integrated in w equals integral_max(a,s)^b g(K-w)/K dw <=(K-h)/K, global density, with equality for s<=a including empty. Define the C trajectory law as positive difference. It has mass 1-A, no empty path, supported on paths whose last cumulative exponent >a; they can individually be extended with some low mark crossing h and remaining marks of total K. Mixture matches exact global Poisson law and S joint measure obeys full trajectory domination and prescribed w marginal. Continuous measure construction, not finite grid. NOT a common C partition law: individual path extensions need not give the same row law under reordered sampling. Any actual lifting of this particular candidate would force no C prefix of sum <=a followed by a disjoint low mark crossing h, else positive stopping density there. This same-row coherence is the next missing step, and full joint deficit compatibility is not asserted.

## Status
Global cut improves elementary mandatory-tail lower bound (h-b)/K=.077. It remains below critical C. To close via this direction one must use joint independently randomized trajectories of the SAME row, or show the C difference not size-biased realizable. First arithmetic unsupported estimate V_(16,rest)^+<=.296; no effective P0, Omega or Goldbach closure. Lean/lake absent; no paid API/reruns, main or workflow edits.
