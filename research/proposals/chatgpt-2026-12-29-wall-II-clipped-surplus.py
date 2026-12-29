"""Exact rational certificates for pair/triple averages and clipped surplus.
No external packages or API. Run: python3 this_file.py
The optional finite check uses actual integer factorizations, not a prime model.
"""
from fractions import Fraction as F
from math import factorial, isqrt, log, ceil
from itertools import combinations

K0, K1, h = F(5,3), F(12,7), F(93,100)
SCALE = 10**12

def down(x):
    return (x*SCALE).__floor__() * F(1,SCALE)

def up(x):
    return (x*SCALE).__ceil__() * F(1,SCALE)

def log_interval(x, n=9):
    assert x >= 1
    z = (x-1)/(x+1)
    s = sum((2*z**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
    return down(s), up(s + 2*z**(2*n+1)/((2*n+1)*(1-z*z)))

def pair(K, clip, n, mode="weight"):
    """Integral over .5<=t<=u<=1, t+u<=K.
    Weight=min(t,clip)+min(u,clip)-clip, or 1.
    Since clip>=K/2, min(t,clip)=t.
    """
    assert K/2 <= clip <= 1
    a, b = F(1,2), F(1)
    pts = sorted({a,K/2,clip,b})
    lo, hi = F(0), F(0)
    for l,r in zip(pts,pts[1:]):
        step=(r-l)/n
        for i in range(n):
            x,y=l+i*step,l+(i+1)*step
            B0,B1=sorted((min(x,K-x),min(y,K-y)))
            g0,_=log_interval(2*B0)
            _,g1=log_interval(2*B1)
            if mode=="count":
                A0,A1=g0,g1
            else:
                c0=min(x,clip)-clip
                c1=min(y,clip)-clip
                A0=B0-a+c0*g1
                A1=B1-a+c1*g0
            lo+=down(step*max(F(0),A0)/y)
            hi+=up(step*A1/x)
    return lo,hi

def triple(K, clip, mode="weight"):
    """Sorted simplex integral of 1/(t*u*z) times 2clip-t-u-z or 1.
    On x,y,z>=0, x+y+z<=H, 1/(1+2x) bounded by alternating
    geometric polynomials of degrees 9,10. Nonnegative products.
    """
    H=K-F(3,2)
    def poly_integral(deg):
        s=F(0)
        for i in range(deg+1):
            for j in range(deg+1):
                for k in range(deg+1):
                    d=i+j+k
                    m=F((-2)**d*factorial(i)*factorial(j)*factorial(k),factorial(d+3))*H**(d+3)
                    if mode=="weight":
                        m*=2*clip-F(3,2)-H*F(d+3,d+4)
                    s+=m
        return F(4,3)*s  # 8 / 3!
    assert 2*clip>=K
    return down(poly_integral(9)),up(poly_integral(10))

def U(K, clip, n):
    # increasing integrand. upper rectangle; lower rectangle for baseline.
    step=(1-clip)/n
    def f(t): return 12*(t-clip)/(t*(5-K-2*t))
    return sum((down(step*f(clip+i*step)) for i in range(n)),F(0)),sum((up(step*f(clip+(i+1)*step)) for i in range(n)),F(0))

def exceptional_upper(K):
    v=K-1
    # area=(3v-2)^2/12, log<= (3v-2)/(1-v), integrand w/(tu)<=4
    return (3*v-2)**3/(3*(1-v))

def report():
    n=2400
    b=pair(K0,F(1),n,"count")
    tc=triple(K0,F(1),"count")
    s=pair(K0,F(1),n)
    ts=triple(K0,F(1))
    B=(b[0]-2*tc[1], b[1]-2*tc[0])
    S=(s[0]+ts[0],s[1]+ts[1])
    j=pair(K0,h,n)
    T=triple(K0,h)
    u=U(K0,h,n)
    threshold=((K0-F(1,2)-h-u[1]-12*T[1])/j[1],
               (K0-F(1,2)-h-u[0]-12*T[0])/j[0])
    for name,v in [("I2",b),("I3",tc),("B",B),("J1",s),("triple correction h=1",ts),("S",S),("J_h",j),("T_h",T),("U_h",u),("threshold",threshold)]:
        print(name,*(float(x) for x in v))
    assert F(".2028") < B[0] <= B[1] < F(".2033")
    assert F(".0790") < S[0] <= S[1] < F(".0795")
    assert F(".212") < K0-F(1,2)-h-u[1]-12*T[1]
    assert F("2.29") < threshold[0]
    # Narrow enough to refute the previous numerical values with substantial margin.
    print("actual B allowed factor",float(F(1,4)/B[1]),float(F(1,4)/B[0]))
    print("actual S allowed factor",float(F(1,6)/S[1]),float(F(1,6)/S[0]))
    print("unclipped AP2 target lower bound",float((F(1,6)-12*ts[1])/s[1]))

    # Uniform all the way to K1, using worst endpoints per cell. Improve C
    # in the hypothetical AP2 while retaining old AP3 cap 4/(2-K).
    # All positive integrals/domains and caps increase with K for fixed h.
    cells=72
    margins=[]
    for i in range(cells):
        a=K0+(K1-K0)*i/cells
        b=K0+(K1-K0)*(i+1)/cells
        # generous rounding; affine c=2.29+3(K-K0) is optional but certified here.
        c=F("2.29")+3*(b-K0)
        ncell=2400 if i<8 else 800
        J=pair(b,h,ncell)[1]+exceptional_upper(b)
        TT=triple(b,h)[1]
        UU=U(b,h,ncell)[1]
        margin=a-F(1,2)-h-UU-c*J-4/(2-b)*TT
        margins.append(margin)
    print("uniform cells",cells,"minimum certified margin",float(min(margins)),"at",margins.index(min(margins)))
    assert min(margins)>0

def finite_checks():
    for P in (101,211,503,1009):
        # Integer ceiling of P^(5/3); correct any float rounding.
        X=ceil(P**(5/3))
        while (X-1)**3>=P**5: X-=1
        while X**3<P**5: X+=1
        assert 2*X<P*P
        N0=X+(X%2)
        Ns=range(N0,2*X+1,2)
        # SPF table.
        spf=list(range(2*X+1))
        for d in range(2,isqrt(2*X)+1):
            if spf[d]==d:
                for m in range(d*d,2*X+1,d):
                    if spf[m]==m: spf[m]=d
        J=[q for q in range(isqrt(P)+1,P+1) if spf[q]==q]
        logq={q:log(q)/log(P) for q in J}
        P2=[(q,r) for q,r in combinations(J,2) if q*r<=2*X]
        P3=[(q,r,s) for q,r,s in combinations(J,3) if q*r*s<=2*X]
        prod=lambda a: __import__('math').prod(a)
        recip2=sum(1/prod(a) for a in P2);recip3=sum(1/prod(a) for a in P3)
        for ell in (3,5,7,min(P,97),P):
            B=S=pairs=triples=0
            for N in Ns:
                m=N-ell; factors=[]
                while m>1:
                    p=spf[m]
                    if p in logq: factors.append(p)
                    while m%p==0: m//=p
                ts=[logq[q] for q in factors]
                j=len(ts); assert j<=3
                ib=int(j>=2); surplus=max(0,sum(ts)-1)
                pp=list(combinations(ts,2)); tt=list(combinations(ts,3))
                assert ib==len(pp)-2*len(tt)
                assert abs(surplus-sum(t+u-1 for t,u in pp)-sum(2-sum(t) for t in tt))<1e-12
                hh=float(h)
                rhs=hh+sum(max(0,t-hh) for t in ts)+sum(min(t,hh)+min(u,hh)-hh for t,u in pp)+sum(2*hh-sum(t) for t in tt)
                assert sum(ts)<=rhs+1e-12
                if j>=2: assert abs(sum(ts)-rhs)<1e-12
                B+=ib;S+=surplus;pairs+=len(pp);triples+=len(tt)
            for actual,tuples,recip in ((pairs,P2,recip2),(triples,P3,recip3)):
                # Exact floor count using N=N0+2j.
                c=0
                for a in tuples:
                    d=prod(a); first=((ell-N0)*pow(2,-1,d))%d
                    c+=max(0,(len(Ns)-1-first)//d+1)
                assert c==actual
                assert abs(actual/len(Ns)-recip)<=len(tuples)/len(Ns)+1e-12
            if ell==P: print("finite P",P,"heights",len(Ns),"B",B/len(Ns),"S",S/len(Ns))
    # these finite checks are not an asymptotic proof
if __name__=="__main__":
    report()
    finite_checks()
