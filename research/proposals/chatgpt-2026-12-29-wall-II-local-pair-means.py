"""Rational upper bounds and finite consistency checks for local pair means.
Run from repository directory: python3 research/proposals/<this-file>.
No API or third-party packages.
"""
from fractions import Fraction as F
from math import isqrt, log, ceil
from itertools import combinations
K0,K1=F(5,3),F(12,7)
h,theta,alpha=F(93,100),F(39,50),F(13,30)
SCALE=10**12
def up(x): return F((x*SCALE).__ceil__(),SCALE)
def lowlog(x,n=9):
    assert x>=1
    z=(x-1)/(x+1)
    return sum((2*z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
def J_upper(K,n=800):
    # integrate t first: b=min(u,K-u), w=t+min(u,h)-h.
    pts=sorted({F(1,2),K/2,h,F(1)})
    out=F(0)
    for l,r in zip(pts,pts[1:]):
        step=(r-l)/n
        for i in range(n):
            x,y=l+i*step,l+(i+1)*step
            b=max(min(x,K-x),min(y,K-y))
            v=min(y,h)-h
            out+=up(step*(b-F(1,2)+v*lowlog(2*b))/x)
    return out

def penalty_upper(Klo,Khi,n=800):
    # On all K in cell: delta<=delta_hi, gamma>=gamma_lo.
    # Integrand penalty (2u/(u-delta)-1) on s>gamma, alpha*u<=delta.
    d=(1-theta)*Khi; g=theta*Klo
    upper=min(F(1),d/alpha)
    lower=max(F(1,2),g/2)
    assert upper<h and lower>d
    if upper<=lower:return F(0)
    pts=sorted({lower,upper}|{x for x in (Khi/2,g-F(1,2)) if lower<x<upper})
    out=F(0)
    for l,r in zip(pts,pts[1:]):
        step=(r-l)/n
        for i in range(n):
            x,y=l+i*step,l+(i+1)*step
            a=max(F(1,2),g-y)
            b=max(min(x,Khi-x),min(y,Khi-y))
            if b<=a:continue
            v=y-h # negative; enlarge interval and use lower bound on log.
            val=(b-a+v*lowlog(b/a))/x
            assert val>=0
            out+=up(step*val*(x+d)/(x-d))
    return out

def D(K): return F(".212")+F(".8")*(K-K0)
def certify():
    local0=J_upper(K0,1800)+penalty_upper(K0,K0,1800)
    print("K0 local upper",float(local0),"fraction good >= ",float(1-local0/D(K0)))
    assert local0<F(".196")
    # Uniform all cells, strict bound E M < .93 D.
    cells=80
    mins=[]
    for i in range(cells):
        a=K0+(K1-K0)*i/cells; b=K0+(K1-K0)*(i+1)/cells
        bound=J_upper(b)+penalty_upper(a,b)
        mins.append(F(".93")*D(a)-bound)
    print("uniform cells",cells,"min .93 D - upper",float(min(mins)), "cell",mins.index(min(mins)))
    assert min(mins)>0
    # Check analytic derivative lower bound of A(K) = K-.5-h-U-C*T3.
    H=K1-F(3,2); dmin=5-K1-2
    Uprime=12*(1-h)**2/(2*h*dmin**2)
    Tmax=(2*h-F(3,2))*F(2,9)*H**3
    Tprime=(2*h-K0)*F(2,3)*H**2
    Cmax=4/(2-K1); Cprime=4/(2-K1)**2
    Aprime=1-Uprime-Cprime*Tmax-Cmax*Tprime
    print("A derivative lower",float(Aprime))
    assert Aprime>F(".8")
    # Prior exact rational certificate f4a32a0: U<=.021832337465, T<=.000193048052.
    A0=K0-F(1,2)-h-F(".021832337465")-12*F(".000193048052")
    print("A(K0) lower",float(A0))
    assert A0>D(K0)

def finite():
    for P in (101,211,503,1009,2003):
        X=ceil(P**(5/3))
        while (X-1)**3>=P**5:X-=1
        while X**3<P**5:X+=1
        H=ceil(X**float(theta))
        qmax=X+H
        spf=list(range(qmax+1))
        for p in range(2,isqrt(qmax)+1):
            if spf[p]==p:
                for m in range(p*p,qmax+1,p):
                    if spf[m]==m:spf[m]=p
        J=[q for q in range(isqrt(P)+1,P+1) if spf[q]==q]
        ex={q:log(q)/log(P) for q in J}
        lab=[q for q in range(3,P+1,2) if spf[q]==q]
        pairs=[(q,r,min(ex[q],float(h))+min(ex[r],float(h))-float(h)) for q,r in combinations(J,2)]
        Ns=range(X+2-X%2,X+H+1,2)
        # Precompute exact weighted pair scores from factorizations for each m.
        table={}
        count_table={}
        for m in range(X-P+1,X+H+1):
            k=m; fs=[]
            while k>1:
                p=spf[k]
                if p in ex:fs.append(p)
                while k%p==0:k//=p
            table[m]=sum(min(ex[q],float(h))+min(ex[r],float(h))-float(h) for q,r in combinations(fs,2))
            count_table[m]=len(fs)*(len(fs)-1)//2
        for ell in (3,5,7,P):
            Y=X-ell
            count=0; score=0.
            # Exact switch: odd b; count larger prime r independently for each q.
            for q in J:
                for b in range(1,(Y+H)//(q*q)+1,2):
                    lo=Y//(q*b);hi=(Y+H)//(q*b)
                    for r in J:
                        if r>q and lo<r<=hi:
                            count+=1;score+=min(ex[q],float(h))+min(ex[r],float(h))-float(h)
            assert count==sum(count_table[N-ell] for N in Ns)
            assert abs(score-sum(table[N-ell] for N in Ns))<1e-8
        M=sum(table[N-ell] for N in Ns for ell in lab)/(len(Ns)*len(lab))
        print("finite",P,"X",X,"H",H,"heights",len(Ns),"mean",M)
if __name__=="__main__":
    certify()
    finite()
