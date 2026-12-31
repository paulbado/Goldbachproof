"""Exact rational verification of low-balanced primitive Poisson/zero-kernel exponent margins. No sampled proof."""
from fractions import Fraction as F
from itertools import product
import sys,time
Q=F
eps=Q('.00001')
eps_den=Q('.000001')
tmax=Q('.6802')
margin=Q('.00005')
klist=(1,2,3,4,5)
def H(h):
    x=min(2*h/(1-h),3*h/(1+h))
    if h<=Q('.25'): x=min(x,max(3*h/(2-3*h),2*h)+eps_den)
    return x

def bound(box):
    (kl,kh),(sl,sh),(al,ah),(bl,bh)=box
    # all direct Poisson cases after outer; both active, only U or V, neither
    # E_D using a+gamma <= lam (actual gamma cancels or drops)
    direct=max(Q(3,2)*ah+kh/2-Q(3,2)+sh/2+Q(3,2)*eps,ah/2-1+eps+(sh+tmax)/2,sh-kl/2-Q(1,2)+eps/2)
    if direct <= -margin: return direct
    B=H(bh) # nondecreasing H, Huxley only below .25 (boundary matches)
    # Poisson * common zero density formula (independent gamma)
    # exact affine corners
    C=max(-a/2+(k-1+eps)/2-k+sh+B*(k-1+eps+2*a)-bl*sl
          for k,a in product((kl,kh),(al,ah)))
    if C <= -margin:return C
    vals=[direct,C]
    # E_k convex in (K,s,a), monotonic in gamma (worst gamma=0)
    for n in klist:
        m=max(-a-bl*sl+(1-Q(1,2*n))*B*(k-1+eps+2*a)+max(0,k-1+eps+2*a-n*(k-s))/(2*n)
              for k,s,a in product((kl,kh),(sl,sh),(al,ah)))
        if m<=-margin:return m
        vals.append(m)
    return min(vals)

def verify(s0,s1,lam):
    regions=[((Q(5,3),Q('1.68')),(Q(s0),Q(s1)),(Q(0),Q(lam)),(Q(0),Q('.25'))),
             ((Q(5,3),Q('1.68')),(Q(s0),Q(s1)),(Q(0),Q(lam)),(Q('.25'),Q('.5')))]
    ct=0; accepted=0; maxbound=Q(-10); st=time.time()
    while regions:
        box=regions.pop(); ct+=1
        E=bound(box)
        if E<=-margin:
            accepted+=1;maxbound=max(maxbound,E);continue
        # weighted widths; h has derivative ~ 1.5-3.5; a ~ 1-2; K ~1, s ~1.
        w=[(b-a)*c for (a,b),c in zip(box,[1,1,2,3])]
        i=max(range(4),key=lambda x:w[x]); a,b=box[i]; m=(a+b)/2
        if b-a < Q('0.00001'):
            print('FAIL',float(E),[[float(x),float(y)] for x,y in box],flush=True);return False
        for ab in [(a,m),(m,b)]:
            b2=list(box);b2[i]=ab;regions.append(tuple(b2))
        if ct%20000==1: print('progress',ct,accepted,len(regions),'time',round(time.time()-st,2),flush=True)
    print('PASS',s0,s1,lam,'nodes',ct,'boxes',accepted,'worst',float(maxbound),str(maxbound),'time',time.time()-st,flush=True)
    return True
if __name__=='__main__':
    for s0,s1,lam in [('1','1.02','.115'),('1.02','1.04','.105'),('1.04','1.06','.1'),('1.06','1.08','.095'),('1.214','1.25','.12'),('1.25','1.27','.11'),('1.27','1.29','.103'),('1.29','1.3','.095')]:
        if not verify(s0,s1,lam): sys.exit(1)
