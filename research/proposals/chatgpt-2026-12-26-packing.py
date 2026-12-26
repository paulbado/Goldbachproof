"""Exact packing thresholds and small exhaustions. Run with assertions."""
from fractions import Fraction as F
from math import prod,isqrt
from itertools import combinations_with_replacement
assert __debug__
h=F('.9998')
G=F('.2495')
c=F(7,4)-3*h/2
assert G<2*h-F(7,4) and 2*G<F(1,2)
T=8*(1/(1+h-F(7,4))-4)/h
assert T<F('.02563')
budget=(3*G**2/2-c*G-(T+F('.005'))*F('.7502')/2)/(F(7,4)*F(3,2))
assert budget>F('.00740')
z=F('.099')
smooth=z**5/prod(F('.666')-i*z for i in range(5))
assert smooth<F('.000541')
assert budget-smooth>F('.0068')
assert 2*F('.020')+F('.055')<z<F(1,8)
print('tail, split, smooth, anchors before extraction',*[float(s) for s in (T,budget,smooth,budget-smooth)])
def pack(items):
    a=b=1
    for q in sorted(items,reverse=True):
        if a<=b:a*=q
        else:b*=q
    return a,b
def abstract():
    tested=0
    for n in range(1,9):
        for v in combinations_with_replacement(range(1,17),n):
            if sum(v)>28 or sum(x for x in v if x>4)>24:continue
            a=b=0
            for w in reversed(v):
                if a<=b:a+=w
                else:b+=w
            assert max(a,b)<=16
            tested+=1
    print('integer packing cases',tested)
def prime_rows():
    Pmax=401
    L=40000
    spf=list(range(L+1))
    for q in range(2,isqrt(L)+1):
        if spf[q]==q:
            for m in range(q*q,L+1,q):spf[m]=min(q,spf[m])
    def factors(n):
        while n>1:
            yield spf[n]
            n//=spf[n]
    ps=[p for p in range(3,Pmax+1) if spf[p]==p]
    tests=0
    found=None
    for p in (11,17,29,41,73,97,149,251,401):
        high=max(i for i in range(p-3,p+1) if i**5000<=p**4999)
        cutoff=max(i for i in range(1,10) if i**2000<=p**499)
        # Exact floor of p^(3*.9998/2)
        top=p**14997
        biglim=int(p**1.4997)
        while (biglim+1)**10000<=top:biglim+=1
        while biglim**10000>top:biglim-=1
        for m in range(3,L+1,2):
            if (m+3)**4>p**7:break
            if (m+p)**3<p**5:continue
            fs=list(factors(m))
            if max(fs)>high:continue
            t=prod(q for q in fs if q>cutoff)
            if t<=biglim:
                x,y=pack(fs)
                assert x*y==m and max(x,y)<=high
                tests+=1
            elif not any(m%d==0 and m//d<=high for d in range(1,high+1)):
                for label in ps:
                    N=m+label
                    if m%label and label<=p and p**5<=N**3 and N**4<=p**7:
                        if found is None or t/p**1.4997<found[0]:
                            found=(t/p**1.4997,p,N,label,fs)
                        break
    print('tested odd products',tests,'example without first budget',found)
    assert found is not None
if __name__=='__main__':
    abstract()
    prime_rows()
