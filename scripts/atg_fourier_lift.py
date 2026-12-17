# Test of the "ATG / Fourier-CRT lift" of the weighted pair incidences (ChatGPT handoff, issue #1, 17 Dec 2026).
# T(N) = sum_{sqrtP<q<r<P, qr<=N} c(u,v) * #{l <= P prime : qr | N-l},  u=log q/log P, v=log r/log P.
# Exact Fourier identity: 1_{d|m} = d^{-1} sum_{h mod d} e(hm/d), so
#   T = sum_d (c/d) sum_h e(hN/d) Sbar(h/d),  S(h/d) = sum_{l<=P prime} e(h l/d).
# h=0 gives the main term M = pi(P) * sum c/d. We measure:
#   - the identity (numerically exact),
#   - the "one owner" fact (each pair has <= 1 prime owner since d > P),
#   - the trivial absolute-value bound E_abs = sum_d (c/d) sum_{h!=0} |S(h/d)| against M.
import numpy as np, math, sys
K=5/3; r_=1.3355
def wl(u): return max(0.0,1-r_*(K-u))
def c(u,v): return max(1/3,1-r_*(K-u-v)-wl(u)-wl(v))
def primes_upto(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return np.nonzero(s)[0]
for P in [211,401,809]:
    pr=primes_upto(P); prset=set(pr.tolist())
    N=int(round(P**K)); N+=N%2
    lp=math.log(P)
    big=[q for q in pr if q>math.sqrt(P)]
    T=M=Eabs=Ident=0.0; maxown=0; npairs=0
    for i,q in enumerate(big):
        for rr in big[i+1:]:
            d=q*rr
            if d>N: break
            npairs+=1
            w=c(math.log(q)/lp,math.log(rr)/lp)
            own=sum(1 for l in pr if (N-l)%d==0); maxown=max(maxown,own)
            T+=w*own; M+=w*len(pr)/d
            ind=np.zeros(d); ind[pr]=1.0
            F=np.fft.fft(ind)                 # F[h] = sum_l e(-h l/d) = conj(S(h/d))
            Eabs+=w/d*np.sum(np.abs(F[1:]))
            Ident+=w/d*np.real(np.sum(np.exp(2j*np.pi*np.arange(d)*(N%d)/d)*F))
    print(f"P={P} N={N} pairs={npairs} maxOwners/pair={maxown}  T={T:.2f}  identity={Ident:.2f}  "
          f"main M={M:.2f}  T/M={T/M:.3f}  E_abs={Eabs:.1f}  E_abs/M={Eabs/M:.1f}  "
          f"P^(2/3)={P**(2/3):.1f}")
