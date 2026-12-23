"""Brute-force check of the local sums T_p(A,j,b) in ChatGPT comment 7976669640 (PR #73 thread): |T_p|<=4p off the zero triple, and the exact degenerate identities."""
import cmath, math
def T(p,A,j,b):
    e=lambda t: cmath.exp(2j*math.pi*(t%p)/p)
    inv=[0]+[pow(x,-1,p) for x in range(1,p)]
    tot=0
    for s in range(1,p):
        si=inv[s]
        S=sum(e(A*si*x + j*si*inv[x]) for x in range(1,p))
        tot+=S*e(b*s)
    return tot
def leg(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
def ram(b,p): return p-1 if b%p==0 else -1
worst=0
for p in [3,5,7,11,13,17,19]:
    for A in range(p):
        for j in range(p):
            for b in range(p):
                t=T(p,A,j,b)
                if A or j or b:
                    worst=max(worst,abs(t)/(4*p))
                    assert abs(t)<=4*p+1e-6,(p,A,j,b,t)
                if b==0 and A and j:
                    assert abs(t-(1+p*leg(-A*pow(j,-1,p),p)))<1e-6
                if (A==0)!=(j==0):
                    assert abs(t+ram(b,p))<1e-6
                if A==0 and j==0:
                    assert abs(t-(p-1)*ram(b,p))<1e-6
print("T_p checks pass; max |T|/(4p) over nonzero triples:",worst)
