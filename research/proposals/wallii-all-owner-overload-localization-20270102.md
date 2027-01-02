# Mur II — overfull high fibers beyond P^.65 without H++
- PI Idriss Olivier Bado / coordinator, 2027-01-02 12 UTC.
- Source PR #121 c1191345d2b4d39374ab131052c15c4fca84fc66; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; extends arithmetic overload note in 6194dfd20fb31661d82e6b733f29acd35951eb36.
- Status: new necessary asymptotic conditions for hypothetical actual BadFamily, independently of H++ or the multi-row bathtub. Uses previous paper low-power mass and internally peeled smooth-core theorem, not formally certified analysis. No P0, no closure.

Let actual BF in the sector P^(5/3)<=N<=P^(42/25), m=π(P)-1, L=log P. Retain the near-full internally peeled core C with all actual prime powers <=U=P/L^5. For q>sqrt(P) active in C let n_q be internal owners including center, x_q=q n_q/m, t_q=log q/L. Such q has exponent one, q does not divide N (internal n_q>1). Low-power mass (prior sieve11 §6; extending the residual BT strip from sqrt(P/2) to sqrt(P) still costs o(P)) and |C|=(1-o(1))m give
    T=Σ_active t_q n_q >= (K-.5-o(1))m,
    Σ_active t_q n_q/x_q = mΣ_active t_q/q <= (.5+o(1))m.
Mertens and q<=U<P justify the budget. Define the ALL-row debit A_c=Σ_active t_q(n_q-c m/q)_+, not restricted to double or triple rows. Then
    A_c/m >= K-.5-c/2-o(1).
For c=1.02 and 2 the respective lower bounds at K=5/3 are 197/300 and 1/6.

For any fixed h∈(.5,1), BT (Montgomery–Vaughan 1973, Thm 2 (1.10), p.121, coprime residue and length P>q, source audited in previous notes) gives n_q<=2P/((q-1)log(P/q)), uniformly. Weighted Mertens on [.5,h] therefore gives
    A_c(q<=P^h)/m <= ∫_.5^h (2/(1-t)-c)_+ dt +o(1).
When c<=2 this is -2 log(1-2(h-.5))-c(h-.5). Use -log(1-v)<=v+v²/(2(1-v)) from the absolutely convergent power series for 0<=v<1.

For c=1.02 and h=.65, the rational upper for the removed debit is .6+.09/.7-.153 = 4029/7000. Residual >=197/300-4029/7000=1703/21000>.08 eventually. For c=2 and h=.55 the corresponding lower bound is 1/6-(.2+.01/.9-.1)=1/18>.055 eventually.

One q>P^h contributes at most t_q n_q <= (2h/(1-h)+o(1))P^(1-h)/L, because t/[q(1-t)] is decreasing throughout q∈[P^h,U] for large P: derivative w.r.t log q has sign -1+1/log q+1/log(P/q)<0, since log(P/q)>=5 log L. Combine m~P/L and the strict residual margins:
    at least .021 P^.65 distinct primes q>P^.65 have INTERNAL n_q>1.02m/q;
    at least .022 P^.55 distinct primes q>P^.55 have INTERNAL n_q>2m/q.
These are simultaneous pointwise necessary conditions, all-row not multi-specific. They survive even if the H++ framework is not used. Note the cutoffs concern q in the peeled core and not just theoretical counts of integers in a residue class.

The earlier nonlinear sparse collision lemma immediately applies to A_c using full-label upper F_c, and the fixed-label excess majorant applies too. Neither implies the uniform exclusion of such anomalous residue classes at a single prescribed N. Crucially this is a new localization, not a stronger global exceptional-height bound. No appeal to probabilistic independence. PNT/Mertens and BT are external primary inputs already mapped in the cycle ledger; low-mass/terminal sieve source explicitly inherited from previous audits. First lock: forbid this collective excess under actual all-row smoothness, or couple it with the stronger multi-only debit when H++ is available.
