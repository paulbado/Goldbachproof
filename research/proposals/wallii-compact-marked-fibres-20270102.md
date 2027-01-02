# Wall II: compact marked fibres with many distinct low divisors
- Lane: ChatGPT coordinator, PI Idriss Olivier Bado, 2027-01-02 14 UTC. Main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 88caf3ec12a3368830a7a05f2228fd4f91d2204a. Issue #1/M2-M3.
- Status: necessary pointwise asymptotic conditions only; inherited paper analytic estimates not formally certified. No H++, F, EH, effective P0 or closure.
- Dependencies: cycle13 marked-overload-composite-moduli §§A–B, compact-band-internal-overload, full-high-bathtub §A only, polylog peeling core. MV 1973 Thm2(1.10) coprime BT, Vaughan BV theorem §1(1)–(4), PNT/Mertens; primary locations and hypotheses in source notes.

## Statement and proof
For actual BF, P prime, N even, K=log_P N in [5/3,42/25], L=log P, m=pi(P)-1, on near-full internally robust core C, let n_q be internal owner number, x_q=q n_q/m, t_q=log_P q, q>sqrt P. All high exponents are one. Let v_i be N-i divided by all its high factors. Mark rows with v_i>P^beta and a low prime base >P^gamma. Use canonical d_i obtained by multiplying the low factors in decreasing order with multiplicities until product exceeds P^beta; P^beta<d_i<=P^(beta+.5).

With c=1.02, eta=.01 and (h,beta,gamma)=(.65,.002,.0000005) or (.63,.005,.00001), retain q in (P^h,P^(1-beta)] with x_q>c and marked count b_q>=eta n_q. New lower bounds simultaneously for both bands: respectively .008 P^.65 and .013 P^.63 distinct q, **each** with at least .006 P^beta/L distinct canonical d_i among its own marked internal rows.

Cycle13 gives A_c(q>P^h)/m >=197/300+c(h-.5)+2 log(2(1-h))-o(1). Terminal deletion q>P^(1-beta) costs at most (500/29)(-log(1-beta))m+o(m) (beta<=.015). Small v deletion costs (84/25)(-log(1-2beta))m+o(m) via full-high switch §A. Ultra-small prime bases cost (42/25)gamma/beta*m+o(m) via BV low-base mass. Delete fibres b_q<eta n_q: their marked overload b_q t_q(1-c/x_q)_+ <=eta t_q n_q; summed <=eta K m by actual factorization. Hence remaining normalized mass >= M-o(1), where
M=197/300+c(h-.5)+2log(2(1-h))-(500/29)(-log(1-beta))-(84/25)(-log(1-2beta))-(42/25)(gamma/beta+eta).
Exact rational upper-log series J16 bounds the lower margins by .03111253946 and .04670421774, strictly larger than .031,.046. Per-q BT maximal mass <=(2h/(1-h)+o(1))P^(1-h)/L because t/[q(1-t)] decreases on this compact band; q|N is excluded by internal multi-ownership, q<=U=P/L^5. Divide by maximum to get the q counts.

For retained q, k_q distinct d_i. Odd labels in same qd fibre are spaced >=2qd; b_q<=k_q(1+P/(2qP^beta)). Since q<=P^(1-beta), this is <=(3/2)k_q P/(qP^beta). But b_q>=.01*c*m/q, so k_q>=(2/3)*.01*c*(m/P)*P^beta >=.006 P^beta/L. Each such D=qd_i truly divides N-i, may exceed P, unique largest prime q. No disjointness of bands. Unlike earlier aggregate composite moduli bound, diversity is now guaranteed separately inside each of polynomially many overfull classes.

## Audit / first lock
Exact checker passed, 100 ordinary prime-label systems with relaxed cutoffs, 1938 marked fibres and 2464 marked incidences; finite spacing/transfer tests only. Lean candidate M23MarkedFibres encodes finite weighted deletion, divisor floor, rational margin checks; pending CI. Need uniform upper on joint marked low-divisor diversity with actual smooth-core constraints, not arbitrary density or BV at large composite moduli. Combine with rough common occupancy and adaptive small-cofactor sieve. No paid calls.
