from math import isqrt,log
from fractions import Fraction
from itertools import combinations
from random import Random

def primes(P):
    ar=bytearray(b'\1')*(P+1); ar[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if ar[p]: ar[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [i for i in range(3,P+1,2) if ar[i]]

rng=Random(2027010205); cases=tests=boxes_checked=0
for P in (101,503,1009,2003,5003,10007,20011,50021):
    I=primes(P); S=set(I); m=len(I)
    Q=[q for q in I if q**5>=P**3 and q**10<=P**7]
    # Exact surrogate weights. The proof holds for any w_d in [0,1].
    W={q:int(1024*log(q)/log(P)) for q in Q}
    pairs=[(q,r,q*r,W[q]*W[r]) for q,r in combinations(Q,2)]
    wscale=1024**2
    B=sum((Fraction(w,d*wscale) for q,r,d,w in pairs),Fraction())
    H=1
    while (H+1)**20<=P: H+=1 # H=floor P^.05, c=.6 and delta=.05
    boxes={}
    for q,r,d,w in pairs:
        key=(q//H,r//H)
        boxes[key]=boxes.get(key,Fraction())+Fraction(w,d*wscale)
    bmax=max(boxes.values(),default=Fraction())
    assert bmax<=Fraction((H+1)**2,min((d for _,_,d,_ in pairs),default=P))
    tmin=Fraction(1000); omin=Fraction(1000)
    for _ in range(40):
        # exact draw of even heights N near P^(5/3); for finite test approximate exponent only to sample N
        lo=int(P**(5/3)); hi=min(P*P-1,lo+P)
        N=2*rng.randrange((lo+1)//2,(hi+1)//2)
        occupied=[]
        rows={}
        xj={}
        for q,r,d,w in pairs:
            assert d>P
            i=N%d
            if i in S:
                occupied.append((q,r,d,w))
                rows[i]=rows.get(i,0)+1
                key=(q//H,r//H)
                xj[key]=xj.get(key,Fraction())+Fraction(w,m*wscale)
        assert len(occupied)<=3*m and max(rows.values(),default=0)<=3
        M=sum((Fraction(w,m*wscale) for _,_,_,w in occupied),Fraction())
        O=sum((Fraction(w,d*wscale) for _,_,d,w in occupied),Fraction())
        if not pairs: continue
        occd={d for _,_,d,_ in occupied}
        T=sum((Fraction(w,wscale)*abs(Fraction(int(d in occd),m)-Fraction(1,d)) for _,_,d,w in pairs),Fraction())
        assert T==B+M-2*O
        Dmin=min(d for _,_,d,_ in pairs)
        assert O<=Fraction(m,Dmin)*M
        assert T>=B+(1-Fraction(2*m,Dmin))*M
        Tboxes=sum((abs(xj.get(j,Fraction())-b) for j,b in boxes.items()),Fraction())
        E=sum((b for j,b in boxes.items() if j not in xj),Fraction())
        assert E>=B-min(B,3*m*bmax)
        assert Tboxes>=B+M-2*min(B,3*m*bmax)
        tests+=1; boxes_checked+=len(boxes); tmin=min(tmin,T); omin=min(omin,E)
    print('P, pairs, H, B, min TV, min empty-box discrepancy:',P,len(pairs),H,float(B),float(tmin),float(omin))
print('exact cases',tests,'box checks',boxes_checked)
