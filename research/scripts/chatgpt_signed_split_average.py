"""Integer bounds for the two marked simplices in PR #139. Python 3.9+."""
from collections import Counter
from math import comb, factorial
from fractions import Fraction as F

T = 450
U = T//18
V = 14*T//100
W = 38*T//100
D = 10**16
assert T%450 == 0

def cells(k):
    # Sorted small coordinates. Last coordinate largest. Ties in grid cells
    # have their full cube mass divided by the internal permutations.
    for a in range(U, T//k+1):
        for b in range(a, (T-a)//(k-1)+1):
            if k == 3:
                yield (a,b), 1+(a==b)
            else:
                for c in range(b,(T-a-b)//2+1):
                    yield (a,b,c), 6 if a==c else 1+(a==b or b==c)

def bounds(k):
    lo,hi,pairs = Counter(),Counter(),Counter()
    for small,mult in cells(k):
        top = T-sum(small)
        bot = top-k+1
        # largest always > .14 on the actual simplex
        marks = sum(x<V for x in small)
        low = high = T*D
        denlo = mult*top
        denhi = mult*bot
        el = max(0,bot-W)
        eh = max(0,top-W)
        for x in small:
            # integrate 1/t between consecutive grid points
            low *= 2
            denlo *= 2*x+1
            high *= 2*x+1
            denhi *= 2*x*(x+1)
            el += max(0,x-W)
            eh += max(0,x+1-W)
        if bot >= small[-1]+1:
            lo[marks,eh] += low//denlo
        mass = (high+denhi-1)//denhi
        hi[marks,el] += mass
        for x in small:
            if x<V:
                pairs[x] += mass
    return lo,hi,pairs

def certificate():
    A,B,M = bounds(3)
    C,E,N = bounds(4)
    # Rigorous enclosure of exp(gamma) by gamma between
    # H_n-log(n+1) and H_n-log(n), then Taylor on exp(H_n).
    n=2000
    h=sum(F(1,i) for i in range(1,n+1))
    # round H_n to simplify the Taylor powers
    a=(10**10*h)//1
    l=F(a,10**10)
    u=l+F(1,10**10)
    assert u<9
    assert sum(l**i/factorial(i) for i in range(51)) > F(1780,1000)*(n+1)
    assert sum(u**i/factorial(i) for i in range(51))+2*u**51/factorial(51) < F(1782,1000)*n
    f=2*F(1780,18000*D)**2
    g=2*F(1782,18000*D)**2
    unit=10000*W
    def score(i,j,e):
        return 15*(unit//19)-10000*e-41*W*comb(i+j,3)
    assert unit%19 == 0
    pos=deep=weighted=neg=upper=0
    for (i,x),s in A.items():
        for (j,y),t in C.items():
            z=score(i,j,x+y)
            pos+=s*t*(z>0)
            deep+=s*t*(25*z>unit)
            weighted+=s*t*max(0,z)
    # positive excess with crude K <= .17, negative part of the
    # unpaired score from the interior cubes only
    for (i,x),s in B.items():
        for (j,y),t in E.items():
            z=score(i,j,x+y)
            upper+=s*t*max(0,z+1700*W*i*j)
    # signed upper by separate nonnegative and negative parts
    base=0
    for (i,x),s in A.items():
        for (j,y),t in C.items():
            neg+=s*t*min(0,score(i,j,x+y))
    for (i,x),s in B.items():
        for (j,y),t in E.items():
            base+=s*t*max(0,score(i,j,x+y))
    def kernel(x,y):
        d=12*T//100
        return min(1700*W,2*(unit//19)+10000*(d-x),
                   2*(unit//19)+10000*(d-y),unit//19+5000*(2*d-x-y))
    pair=sum(s*t*kernel(x,y) for x,s in M.items() for y,t in N.items())
    out=[f*sum(A.values())*sum(C.values()),g*sum(B.values())*sum(E.values()),
         f*pos,f*deep,f*weighted/unit,g*upper/unit,(f*neg+g*(base+pair))/unit]
    print("J lower/upper, positive lower, >.04 lower, excess lower/upper, signed upper")
    print([float(v) for v in out])
    assert out[0]>F(".12594") and out[1]<F(".13351")
    assert out[2]>F(".04001") and out[3]>F(".03656")
    assert out[4]>F(".01043") and out[5]<F(".01923")
    assert out[6]<-F(".00721")


def diagnostics():
    # Exact finite-field check of both local normalizations.
    for m in (3,5,7,11,13,17,19):
        for p in (2,3,5,7,11,13,17,19,23,29,31):
            mean=F()
            for n in range(p):
                if (p==2 and n) or (p==m and not n) or (p==3 and m%3==2 and n):
                    continue
                g=F(2,m) if p==m else F(len({n,(1-m)*n%p}-{0}),p-1)
                mean+=(1-g)/p
            valid=sum(((m-1)*q+ell)%p != 0 for q in range(1,p) for ell in range(1,p))
            local=F(p*valid,(p-1)**3)
            assert mean==F((p-1)**2,p*p)*local*(F(m-1,m) if p==m else 1)
    # Actual finite height check of the correction to the limiting score.
    from math import log
    X=100000
    H=int(X/log(X)**3)
    spf=list(range(2*X+1))
    for p in range(2,500):
        if spf[p]==p:
            for j in range(p*p,2*X+1,p):
                if spf[j]==j:
                    spf[j]=p
    def factors(v):
        fs=[]
        while v>1:
            fs.append(spf[v])
            v//=spf[v]
        return fs
    rows=positive=0
    for ell in range(H//2+1,H+1):
        if spf[ell]!=ell:
            continue
        for q in range((X-ell+2)//3,(2*X-ell+2)//3):
            r=2*q+ell
            N=q+r
            if N%2 or not N%3:
                continue
            a,b=factors(q),factors(r)
            if sorted((len(a),len(b)))!=[3,4]:
                continue
            if len(set(a+b+[ell]))!=8 or min(a+b)**18<2*X:
                continue
            rows+=1
            t={p:log(p)/log(X) for p in a+b}
            i,j=([p for p in fs if p**100<=X**14] for fs in (a,b))
            correction=.0041*comb(len(i)+len(j),3)
            pairs=sum(min(.17,2/19+(.12-t[p])/.38,2/19+(.12-t[v])/.38,
                          1/19+(.24-t[p]-t[v])/.76) for p in i for v in j)
            direct=48/19-sum(max(0,1-u/.38) for u in t.values())+pairs-correction
            limit=15/19-sum(max(0,u-.38) for u in t.values())/.38+pairs-correction
            error=log(q*r/X**2)/(.38*log(X))
            assert abs(direct-limit-error)<1e-12 and error<0
            positive+=direct>0
    print("finite m=3, X=100000, H, J, positive",H,rows,positive)
    assert rows>positive>0


if __name__=="__main__":
    certificate()
    diagnostics()
