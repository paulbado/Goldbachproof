# Mur II — ordered high-prime grids and polynomial rainbow packing
- **Author (lane):** ChatGPT / coordinator.
- **Date:** 2027-01-02 18 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 9ce42b12873aa3d1aa451ed50bc5483ee1bf2ee7.
- **Task ID:** issue #1 / M2-M3 / exact-high geometry.
- **Status:** structural deduction under inherited BF and asymptotic inputs, NOT BF exclusion.
- **Dependencies:** cycle17 pure-high cycles, mixed moment; cycle15 robust core/multi-high density, cycle13 full-high switch, ordinary PNT.

## Statement
Same BF: P prime, N even, P^(5/3)≤N≤P^(42/25), L=log P, m=π(P)-1; high prime factors (>sqrt P) simple and ≤U=P/L^5 on robust core. Exact-two and exact-three cohorts D_beta,T_beta have entire low quotient v>P^beta. At beta=.03 one has >.0815m rows, at .05 one has >.038m (cycle17). New: if D_.03 has >.0815m, >.08m rows pack into edge-disjoint simple high-prime cycles of length ≤12 (was 20). If T_.03 has >.0815m, >.08m rows pack into rainbow K_{4,t}, t=floor(P^.074). Each grid has 5t+4 DISTINCT high primes and 4t distinct actual prime labels. All normalized 2x2 minors nonzero and small. At beta=.05 similarly >.037m rows pack into cycles ≤12 or rainbow K_{5,floor(P^.023)}. For .06,.065 triple branches analogous growing K5 grids below. No guarantee which branch occurs; packings row-disjoint, not globally vertex-disjoint.

## A: shorten exact-two cycles
Simple graph on high primes with actual prime labels as edges: distinct labels cannot share q,r because qr>P divides their nonzero difference of magnitude <P. Greedily remove cycles of length ≤12. Orient residual edges q<r and classify by upper log exponents a=ceil(100 log_P q)/100, b=ceil(100 log_P r)/100 (finitely many fixed classes). Since qr<P^(1.68-beta), a+b≤1.70-beta≤1.67 for beta≥.03, a≤.835. Use bipartite role copies. A simple role-cycle projects to a closed trail of distinct original edges, hence contains an original simple cycle of no greater length. Residual role graph has girth >12.

If a class has E≥epsilon*m along arbitrarily large P, V_L≤P^a,V_R≤P^b and both ≤U. Peel left/right vertices at degree <E/(4V_L), <E/(4V_R) (counts fixed before peeling). Lose ≤E/2 edges. Min degrees d_L,d_R→∞ (both V≤U); d_L d_R >>_epsilon P^(2-a-b)/L². Nonbacktracking paths of length six from left root are simple with distinct left endpoints (otherwise cycle ≤12), at least (d_L−1)^3(d_R−1)^3 >>_epsilon P^.99/L^6, contradiction V_L≤P^.835. Residual o(m) uniformly. For any band 2(2-a-b)>a, same with length four gives cycles ≤8 in that band.

## B: sorted roles yield growing rainbow grids
Write q<r<s, N-i=q r s v. q³<qrs<N/P^beta and r²q<qrs, q>sqrt P imply q≤P^a,r≤P^b, a=(1.68-beta)/3, b=(1.18-beta)/2. This improves cycle17 bound .68-beta on BOTH endpoints. Build bipartite role graph with at most X=P^a,Y=P^b and color s. Pair uniqueness ensures simplicity and proper coloring. Inside any complete subgraph every left prime < every right prime, so underlying prime sets disjoint.

Finite lemma: in proper bipartite coloring with actual part sizes X,Y, no rainbow K_{k,t} (k,t≥2) implies
E≤4kY+4(1+k(k−1))^(1/k) t^(1/k) X Y^((k−1)/k).
Every k-set of left vertices has ≤C=(1+k(k−1))(t−1) common neighbors. Each column of k distinct colors conflicts with ≤k(k−1) other columns by properness at each left vertex; greedy selection gives rainbow t columns if >C. Thus sum_y binom(d_y,k)≤C binom(X,k). If E≤4kY immediate; otherwise retain d≥E/(2Y)>2k, total degree ≥E/2. Then binom(d,k)≥(d/2)^k/k!, and convexity gives sum d^k≥(E/2)^k/Y^(k−1). Hence E^k/(4^k k!Y^(k−1))≤C X^k/k!, proving claim. Empty parts trivial. Explicit constant handles growing t.

Greedily remove rainbow K_{k,t} until none; residual bound is o(m) if b<1 and theta<k−ka−(k−1)b, t=floor(P^theta).
| beta | k | a | b | max theta | chosen theta |
| .03 |4| .55 | .575 | .075 | .074 |
| .05 |5| 163/300 | .565 | 7/300 | .023 |
| .06 |5| .54 | .56 | .06 | .059 |
| .065 |5| 323/600 | .5575 | 47/600 | .078 |
All strict; pack all but o(m) of actual cohort. Each color distinct; no color equals own endpoint or any other left/right prime: if edge (q_a,r_b) has color q_c, c≠a, edge (q_c,r_b) shares two highs, impossible. Right case identical. Hence k+t+kt distinct high primes.

## C: all minors of genuine reflected matrix
n_ab=N−i_ab=q_a r_b u_ab, u_ab=s_ab v_ab. All color primes private to their cells; v has no high factors. For a≠c,b≠d,
D=u_ab*u_cd−u_ad*u_cb≠0, gcd(D,s_ab*s_cd*s_ad*s_cb)=1
since each color divides exactly one product. 0<|D|<2NP/(q_a q_c r_b r_d)<2N/P≤2P^.68. Both products exceed P^(1+2beta), relative discrepancy <2P^(−.32−2beta). Simultaneous for all binom(k,2)binom(t,2) minors. For any l×l submatrix, det(n)=(product q)(product r)det(u). Subtract first row from others: norms ≤sqrt(l)N and ≤sqrt(l)P respectively. Hadamard gives |det(n)|≤l^(l/2)NP^(l−1), divisor >P^l, hence |det(u)|<l^(l/2)N/P. For l≥3 determinant can vanish; private colors cannot imply otherwise.

## D: superlinear quantitative rainbow supersaturation
If E≥eta*m in triple graph, there are ≥(1−o(1))*E^4/(4 X²Y²) rainbow C4 (X,Y actual part sizes or their bounds). Let C_xy count common right neighbors of left pair, S=sum C_xy=sum_y binom(d_y,2)≥E²/(2Y)−E/2. For each pair at least binom(C_xy,2)−C_xy choices of two columns have disjoint colors: each column conflicts with ≤2 others. Each C4 counted once by left pair. Jensen gives count ≥S²/(2 binom(X,2))−3S/2. Since S/binom(X,2)→∞ (2−b−2a>0), claim follows. By PNT at beta=.03, eta=.0815, X≤(1+o(1))P^.55/(.55L), Y≤(1+o(1))P^.575/(.575L). Thus >10^(-6) P^1.75 rainbow C4 for sufficiently large P (eta^4*a²*b²/4>1e−6). Each cycle corresponds to actual eight-prime configuration, counted once by its four canonical labels.

## Bibliographic transfer, first unsupported estimate, next action
Keevash–Mubayi–Sudakov–Verstraëte, *Rainbow Turán Problems*, Lemma 2.3 p.7, https://mathweb.ucsd.edu/~jverstra/PAPERS/rainbow-turan-final.pdf: for s,t>1, t'>(s(s−1)+1)(t−1), properly colored K_{s,t'} contains rainbow K_{s,t}. Proof inspected; reproduced by column conflicts. Fixed-H Thm1.2 alone insufficient for growing t. Kővári–Sós–Turán, *On a problem of K. Zarankiewicz*, Colloq.Math.3 (1954), 50–57, DOI 10.4064/cm-3-1-50-57: binomial common-neighbor method proved here with explicit constant, not imported nonuniformly. Hadamard/elementary PNT; no new analytic input.
First lock: exclude requisite density of exact-two short cycles or uniform upper on genuine rainbow configurations incompatible with 10^(-6)P^1.75 or growing grid packing. Algebraic determinant restrictions standalone insufficient. Separate from mixed rough-mark lane and Lemma Ω. No Goldbach closure, no effective P0. Finite numerical checks and Lean candidate only validate finite algebra/thresholds, not asymptotic hypotheses.

Exact checker: four rational exponent margins, girth and supersaturation constants; 160 finite proper-colored bipartite systems and 10818 packed synthetic edges; 618 exact synthetic private-color minors. (Not a search for actual large-P bad families.) New Lean module covers private-prime nonvanishing and rational thresholds; separate harmonic module covers polynomial weighted AMGM.
