"""Certified rational grid enclosure for Selberg exponent denominator.
No external model calls. Only Python stdlib.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import prod
@lru_cache(None)
def logb(r,n=24):
    assert r>=1
    if r>2:
        a,b=logb(r/2,n);c,d=logb(F(2),n);return a+c,b+d
    z=(r-1)/(r+1)
    v=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
    return v,v+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def merge(intervals):
    out=[]
    for a,b in sorted(intervals):
        if a>=b:continue
        if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(out[-1][1],b))
        else:out.append((a,b))
    return out
def intervals(L,eta,delta,A=None):
    out=[(eta*delta,min(eta,L))]
    if A is not None:out.append((A,L))
    return merge(out)
def ceil(x):return -((-x.numerator)//x.denominator)
def floor(x):return x.numerator//x.denominator
def coeffs(w,M,S,upper):
    # [z^n] exp(sum_j w_j z^j / S), scaled by S.
    a=[S]+[0]*M
    js=[(j,j*w[j]) for j in range(1,len(w)) if w[j]]
    for n in range(1,M+1):
        v=0
        for j,wj in js:
            if j>n:break
            v+=wj*a[n-j]
        q=n*S
        a[n]=(-(-v//q) if upper else v//q)
    return F(sum(a),S)
def denom(L,I,M=1024,S=10**22):
    assert L>0 and all(0<a<b<=L for a,b in I)
    I=merge([(a/L,b/L) for a,b in I])
    wlo=[0]*(M+1);whi=[0]*(M+1);zero=F(1)
    for j in range(M):
        aa,bb=F(j,M),F(j+1,M)
        lows=[];highs=[]
        for a,b in I:
            l=max(a,aa);u=min(b,bb)
            if l<u:
                lo,hi=logb(u/l);lows.append(lo);highs.append(hi)
                if j==0:zero*=u/l
        # ceil jump to j+1 -> smaller denominator; floor to j -> bigger.
        wlo[j+1]=floor(S*sum(lows,F(0)))
        if j>0:whi[j]=ceil(S*sum(highs,F(0)))
    Glo=coeffs(wlo,M,S,False)
    full=prod((b/a for a,b in I),start=F(1))
    Ghi=min(full,zero*coeffs(whi,M,S,True))
    assert 1<=Glo<=Ghi<=full
    return Glo,Ghi,full
def dickman_constants():
    # gamma < H_n-log(n) and rigorous rational logarithm bounds.
    n=1000
    gamma_upper=sum((F(1,i) for i in range(1,n+1)),F(0))-logb(F(n))[0]
    assert gamma_upper<logb(F('1.782'))[0]
    Cgam=F('1.782')
    # Exact DDE formula for 2<s<3; decreasing integrand
    # (s-t)(1-log(t-1))/t permits a rigorous left-quadrature upper bound.
    L=F('.09946');eta=F('.04');s=L/eta
    assert 2<s<3
    m=512;dx=(s-2)/m
    su=F(0)
    # Round each upper summand upward to avoid huge denominators.
    S=10**18
    for i in range(m):
        t=2+i*dx
        su+=F(ceil(S*(s-t)*(1-logb(t-1)[0])/t*dx),S)
    lu=logb(F(2))[1]
    cdf_over_c=3-2*lu+(s-2)*(1-lu)-su
    assert cdf_over_c>0
    const=Cgam/cdf_over_c
    print('uniform pure tiny CDF coefficient upper',float(const),flush=True)
    assert const<F('1.039')
    print('uniform disjoint and overlap coefficients upper',float(Cgam*F('.05')/L),float(Cgam*eta/L),flush=True)
    assert Cgam*eta/L<F('.717')
def run():
    # Test exact two-prime toy interval: if a>L/2, only 0 or 1 jump.
    glo,ghi,_=denom(F(1),[(F(3,5),F(9,10))],128)
    lo,hi=logb(F(3,2));assert glo<=1+lo<=1+hi<=ghi
    print('exact one-jump bracket',float(glo),float(ghi),flush=True)
    dickman_constants()
    L=F('.09946');eta=F('.04')
    for dc in map(F,['.1','.01','.001']):
        for name,A in [('pure',None),('disjoint',F('.05')),('overlap',F('.02'))]:
            I=intervals(L,eta,dc,A)
            # fine enough for .001 lower cutoff, includes downward zero bin.
            lo,hi,full=denom(L,I,2048)
            low=1/hi;up=1/lo
            print('delta',str(dc),name,'cap interval',float(low),float(up),
                  'Euler lower',float(1/full),'ratio cap/delta upper',float(up/dc),flush=True)
            if dc==F('.1') and name=='pure':
                assert up<F('.104')
            if dc==F('.1') and name=='disjoint':
                assert up<F('.08')
    # Check certified strict improvement over .156728648 (previous note).
    lo,hi,full=denom(L,intervals(L,eta,F('.1')),256)
    assert 1/lo<F('.156')
if __name__=='__main__':run()
