# FA-D audit and collective incidence-graph strengthening

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; stacked on Proposition FA head `6f6e63acdb169a19fd263f33ec91a1b8676f62bc`
- **Task ID:** issue #1 / FA-D / joint deficits
- **Status:** audited reduction with a new deterministic strengthening. The switched polylogarithmic tail and the incidence deductions are proved below. The first remaining analytic input is the log-uniform fixed-level H++ estimate in §2.
- **Assumptions:** Proposition FA as cross-audited in PRs #31 and #33; the rank-chain private-certificate injection already used in the FA proposal; the dimension-two Selberg upper-bound sieve in Gyujin Oh, *Applications of the Selberg sieve*, Theorem 1.1, https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf.
- **Dependencies:** `research/proposals/chatgpt-2026-12-22-modulus-adapted-factorable-dispersion.md`; `research/audits/chatgpt-2026-12-22-fa-verification.md`; `scripts/fa_d_incidence_checks.py`.

## Statement

Let (L=log P), (	heta=0.7498), (eta=10^{-5}), and (delta=1/200000). Assume the FA mass bound and the top-tail estimate stated in the proposal. For every bad family with
[
  5/3leq K=rac{log N}{log P}leq2-arepsilon
]
and all sufficiently large (P), let
[
 mathcal Q_*={q:P^	heta<qleq P^{1-eta}, q {m prime}, m_D(q)geq P^delta}.
]
Then the proposal's row conclusion can be strengthened simultaneously to
[
egin{aligned}
 #{ellin D:exists qinmathcal Q_*, qmid N-ell}
   &geq 10^{-4}rac P L,\
 |mathcal Q_*|&geq10^{-4}rac{P^	heta}{L},\
 #igl{{ell_1,ell_2}subset D:
   exists qinmathcal Q_*, qmidell_1-ell_2igr}
   &geq5cdot10^{-5}rac{P^{1+delta}}L.
end{aligned}
]
The row pairs in the last line are distinct: a difference of absolute value (<P) cannot be divisible by two primes exceeding (P^	heta), since (2	heta>1).

This is a structural consequence, not a contradiction. Its lower pair count is still far below the available (O(P^2/L^2)) pairs of prime rows.

## Proof or derivation

### 1. Mass available after the top tail

Proposition FA at (	heta=0.7498) gives
[
 sum_{q>P^	heta}log q,n_N(q)geq0.0005P.
]
If
[
 sum_{P^{1-eta}<qleq P}log q,n_N(q)
   leq(0.0002+o(1))P,
]
then, after deleting nondeficient rows by the private-certificate injection exactly as in the proposal,
[
 M_*:=sum_{qinmathcal Q}log q,m_D(q)
   geq(0.0003-o(1))P,
 qquad
 mathcal Q=(P^	heta,P^{1-eta}].
]
The primes with (m_D(q)<P^delta) contribute at most
[
 P^deltasum_{qleq P^{1-eta}}log q
 ll P^{1-eta+delta}=P^{1-1/200000}=o(P).
]
Hence the same lower bound, with (0.0003-o(1)), holds on (mathcal Q_*).

### 2. The intermediate tail and its exact uniformity obligation

Use H++ with the fixed level (lambda=0.1). The claimed off-diagonal exponent at (K=2,t=1) is
[
 rac12+rac{3}{20}+rac14=0.90.
]
The diagonal is asserted in the FA proposal in the log-uniform form
[
  Oigl((PQ)^{1/2}L^Cigr)
]
for some fixed (C), after keeping the bounded sieve coefficients, the (O(RHlog R)) diagonal count, and the rapidly decreasing dyadic (h)-weights separate.

On
[
 P^{1-eta}<Qleq P/L^B
]
the largest diagonal is (O(P L^{C-B/2})). After (O(L)) dyadic blocks it is (o(P)) whenever
[
 B>2C+4.
]
The off-diagonal remains (P^{0.90+o(1)}). The main-term density is (2/lambda=20), so integration over a (t)-interval of width at most (eta) gives
[
  (20eta+o(1))P=(0.0002+o(1))P.
]
Thus the claimed coefficient is correct **provided the displayed logarithmic diagonal is written with one fixed (C), uniformly up to (Q=P/L^B)**. This is the first analytic obligation; a fixed-(t) (P^{o(1)}) statement alone is insufficient.

### 3. The polylogarithmic tail by switching

Consider (q>P/L^B) and write
[
 N-ell=bq.
]
Apart from at most (O(1)) endpoint values, a nonempty (q)-interval for fixed (b) has length
[
 X_basymp P/bgeq P^arepsilon/L^B,
]
and
[
 rac{N-P}{P}<b<rac{NL^B}{P}.
]
Endpoint intervals shorter than (P^arepsilon/L^B) have total weighted contribution (o(P/L)) by the trivial bound.

If ((b,N)>1), primality of (N-bq) forces it to be a prime divisor of ((b,N)); the total of these exceptional pairs is (P^{1-arepsilon+o(1)}), hence negligible after the (log q) weight. We may therefore suppose ((b,N)=1).

For fixed (b), sieve simultaneously the two linear forms
[
 q,qquad N-bq.
]
For (p
mid2bN) there are two excluded residue classes modulo (p); primes dividing (2bN) contribute the usual local factor. Theorem 1.1 of the cited Selberg-sieve notes, with a fixed level (z=P^{carepsilon}), gives
[
 #{qin J_b:q, N-bq {m prime}}
 ll_{arepsilon}
 rac{X_b}{L^2},mathfrak S(b,N)
 +P^{O(carepsilon)+o(1)}.
]
Here one may take
[
 mathfrak S(b,N)ll
 prod_{substack{pmid bN\p>2}}left(1+rac{2}{p}ight).
]
The fixed (N)-part is (O((log L)^2)), while the (b)-part has bounded mean because its prime increments have convergent mean series (sum_p O(p^{-2})). Since the (b)-range has multiplicative width (O(L^B)),
[
 sum_brac{mathfrak S(b,N)}b
 ll_{arepsilon,B}(log L)^3.
]
Multiplying by (log qll L) yields the main term
[
 ll_{arepsilon,B}Prac{(log L)^3}{L}=o(P).
]

There are (O(P^{1-arepsilon}L^B)) values of (b). Choosing (c>0) sufficiently small makes the total weighted Selberg remainder
[
 P^{1-arepsilon+O(carepsilon)+o(1)}=o(P/L).
]
Consequently
[
 sum_{P/L^B<qleq P}log q,n_N(q)
 ll_{arepsilon,B}Prac{(log L)^3}{L}=o(P).
]
This proves the switched part of the proposed top-tail estimate without any fixed-(t) limiting argument.

### 4. Rows, distinct primes, and shared pairs

On (mathcal Q_*),
[
 M_*=(0.0003-o(1))P.
]

**Rows.** A row contributes at most
[
 sum_{qmid N-ell}log qleqlog(N-ell)leq2L.
]
Therefore at least ((0.00015-o(1))P/L) distinct deficient rows occur; the stated (10^{-4}P/L) is safe.

**Distinct large primes.** Spacing in an interval of length (P) gives
[
 m_D(q)leq P/q+1leq2P^{1-	heta}=2P^{0.2502}.
]
Thus one prime contributes at most (2P^{0.2502}L) to (M_*), and
[
 |mathcal Q_*|geq(0.00015-o(1))rac{P^	heta}{L}.
]
Again (10^{-4}P^	heta/L) is safe.

**Distinct shared row pairs.** Since (m_D(q)geq P^delta), for large (P)
[
 {m_D(q)choose2}geqrac14P^delta m_D(q).
]
Also
[
 sum_{qinmathcal Q_*}m_D(q)geq M_*/L.
]
Hence
[
 sum_{qinmathcal Q_*}{m_D(q)choose2}
 geq(0.000075-o(1))rac{P^{1+delta}}L.
]
If two different primes in (mathcal Q_*) divided the same nonzero row difference, their product would exceed (P^{2	heta}>P), impossible because the difference is (<P). The pairs counted above are therefore distinct, and the conservative constant (5cdot10^{-5}) follows.

## First unsupported estimate / gaps

1. The fixed-level H++ diagonal must be written with an explicit fixed logarithmic exponent (C), uniform for (Qleq P/L^B). Once that is supplied, choosing (B>2C+4) closes the intermediate tail.
2. The private-certificate injection is imported from the rank-chain work. The exact definition must be quoted when FA-D is integrated: the argument needs at most one nondeficient row per prime base, not merely per prime power.
3. The Selberg-sieve citation used here is an expository source. A publication version should replace it with a precise book theorem, but the local densities and the summed remainder are written explicitly above.
4. No Lean claim is made. The new pair-uniqueness lemma is elementary enough to formalize later; the sieve and FA inputs remain external analysis.

## Quantitative gain (or quantified obstruction)

FA-D can be strengthened from one row lower bound to a three-part incidence graph:

- at least (10^{-4}P/L) deficient row vertices;
- at least (10^{-4}P^{0.7498}/L) large-prime vertices;
- at least (5cdot10^{-5}P^{1+1/200000}/L) distinct row pairs sharing one of those primes.

This does not by itself contradict the available (O(P^2/L^2)) pair space. It identifies the next concrete target: prove that deficient rows cannot support that many large-prime-divisible differences, or obtain an upper bound saving (P^delta) over the trivial pair count.

## Next action

Independently audit the fixed-(lambda) H++ diagonal with all logarithmic losses exposed. If it passes, audit the private-certificate injection in its exact quantified form. Only then should FA-D be promoted from a conditional reduction. The new incidence graph suggests a focused next lemma: an upper bound for
[
 sum_{q>P^{0.7498}}{m_D(q)choose2}
]
using the defining joint deficits rather than spacing alone.
