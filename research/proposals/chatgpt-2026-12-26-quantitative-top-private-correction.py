"""Exact finite checks of the correction, not tests of the asymptotic sieve."""
from fractions import Fraction as F
from math import isqrt, log, ceil, floor

def primes(n):
    a = bytearray(b'\x01')*(n+1); a[:2]=b'\x00\x00'
    for q in range(2,isqrt(n)+1):
        if a[q]: a[q*q:n+1:q]=b'\x00'*((n-q*q)//q+1)
    return [q for q in range(2,n+1) if a[q]]
def factors(x, ps):
    a={}
    for q in ps:
        if q*q>x: break
        while x%q==0:
            a[q]=a.get(q,0)+1; x//=q
    if x>1: a[x]=a.get(x,0)+1
    return a

d=F(1,760)
assert (3+F(1,31))*d-F(1,248)==-F(1,23560)
assert 4*d<F(1,3) and 2*d<F(1,10) and 3*d<F(2,7)
assert F(1,2)+3*d<1
ps=primes(12000)
families=rank=0
example=None
for P in [p for p in ps if 11<=p<=199]:
    labels=[q for q in ps if 3<=q<=P]; p=labels[-2]
    assert 2*p>P-3
    T=floor(log(P))
    for N in range(2*ceil(P**(5/3)/2),2*floor(P**(12/7)/2)+1,2):
        # Exact inclusion in the rational-power band:
        if N**3<P**5 or N**7>P**12: continue
        occ={}
        for ell in labels:
            for q,e in factors(N-ell,ps).items():
                for a in range(1,e+1):
                    occ.setdefault((q,a),[]).append(ell)
        high={ell for (q,a),v in occ.items() if q>=P for ell in v}
        assert all(a==1 and len(v)==1 for (q,a),v in occ.items() if q>=P)
        priv={v[0] for (q,a),v in occ.items() if len(v)==1}
        low={q for q,a in occ if q*T<=P}
        top=sum(len(v) for (q,a),v in occ.items() if a==1 and q<P<q*T)
        assert high<=priv and len(priv)-len(high)<=len(low)+top
        for num,den in ((1,2),(4,5)):
            # Multiplicative versions of exp(W_B), exp(J), exp(pollution)
            W=J=R=1
            for (q,a),v in occ.items():
                if q>=P: J*=q
                if len(v)==1 and q**(a*den)>P**num:
                    W*=q
                    if q<P:R*=q
            assert W==J*R
        if N>=3*p+3 and any(N%p==ell%p for ell in labels[:-1]):
            assert len(occ[(p,1)])==1 and p**5>P**4
            rank+=1
            if example is None and P>=101: example=(P,N,p,occ[(p,1)][0])
        families+=1
print("Exact band families:",families,"previous-rank instances:",rank)
print("Previous-prime private but not >=P witness example (P,N,p,label):",example)
print("Exponent margin:", (3+F(1,31))*d-F(1,248))
