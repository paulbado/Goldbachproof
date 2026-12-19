"""Outward integer bounds for a mixed small-prime test on semiprimes."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Enable assertions")

def up(a,b):
    return -(-a//b)

# Enclose Dickman by integrating over a unit interval.
H=60000
S=10**14
K=5*H//3
a=H//3
b=H//2
eps=H//6000
assert H%6000==0
low=[S]*(2*K+1)
high=[S]*(2*K+1)
totlo=(H-1)*S
tothi=H*S
for j in range(H+1,2*K+1):
    low[j]=totlo//(j-1)
    high[j]=up(tothi,j)
    totlo+=low[j]-low[j-H+1]
    tothi+=high[j]-high[j-H]
assert low[2*K]>0
def J(v):
    c=low[2*(v+1-b+eps)]-2*high[2*(v-a-eps)]
    assert c<0
    return S+(S*c)//low[2*(v+1)]
bound1=min(J(v) for v in range(K-7*H//10-eps,K-b))
bound2=min(J(v) for v in range(K-H-eps,K-b))
bound0=min(J(v) for v in range(K-eps,K))
print("row minima",bound0/S,bound1/S,bound2/S)
assert 4*bound0>S and 100*bound1>-58*S and 100*bound2>-108*S

# Mean high-prime price on the reference distribution.
end=7*H//6-eps
r=4*H//3
bottom=sum(S//(j+1) for j in range(r,K))
mid=sum(up(S,j) for j in range(end,r))
top=sum(up(S*(S-low[2*(K-j)]),j*low[2*(K-j)]) for j in range(H,end))
price=F(bottom-mid-top,S)
logK=F(sum(up(S,j) for j in range(H,K)),S)
print("price",float(price))
assert price>F('.057')

# Reuse the exact triangle arrays, prime tilt bounds and validated checker.
with redirect_stdout(StringIO()):
    env=run_path(str(Path(__file__).with_name("conditional_marginals_20261219.py")))
n,N=env['n'],env['N']
P=env['S']
assert n==90 and N==7200
s=env['K']
R=env['pair']
grid=N//30
upper1=upper2=F(0)
c=F(1)
for i,block in enumerate(env['blocks']):
    h=F(15+i,30)
    k=F(5,3)
    f=(6-k-3*h)/6
    d=max(1-h,f,f+(2*h-k)/18,f+(15*h-7*k)/246,f+(8*k-15*h)/246,
          f+min((k-2*h)/18,(h-k/3)/4),f+min((k-2*h)/18,(2*k/3-h)/22,(k-1)/24))
    D=up(n*d.numerator,d.denominator)
    # A rigorous upper bound on capacity via log((n-D)/D).
    ratio=F(n-2*D,n)
    assert 0<=ratio<=F(1,2)
    capacity=env['digits'](n-D,D)+2*ratio**33/(1-ratio**2)
    for x in range(D,n//3+1):
        for y in range(x,(n-x)//2+1):
            for l in (1,2):
                z=n-x-y-l
                if z>=y:
                    capacity+=env['area'](x,y,z)
    ledge=[F(0),F(0)]
    data=list(map(int,block.split()))
    for j in range(0,len(data),4):
        x,y,l,B=data[j:j+4]
        z=n-x-y-l
        mass=F(B,10**8)
        capacity+=(2 if z<D else 1)*mass
        ledge[l-1]+=2*n*mass*(x,y,z).count(44)
    factor=F(1) if D<=44 else min(ledge)*F(44*46,90**2)
    assert 0<factor<=1
    # Integrate the individual lower bounds from the prime tilt.
    tot=0
    for t in range((15+i)*grid,(16+i)*grid,4):
        p=t*env['steps'][i]*env['lo'][2*(s-t)]*P//env['normhi']
        p+=sum(R[u-(s-N//2)][0]//(u+1-t)
               for u in range(max(s-N//2,t+4+N//2),min(s,t+N)))
        assert p>P
        tot+=p-P
    removed=F(4*tot,P*grid)*factor/capacity
    assert 0<removed<1
    c+=removed/20
    if i<6:
        upper1+=(1-removed)/(15+i)
    else:
        upper2+=(1-removed)/(15+i)

base=price*c-F('.58')*upper1-F('1.08')*upper2
extra=F('.25')*(1-F(7,4)*logK-upper1-upper2)
print("medium count upper, high intensity lower",
      float(upper1),float(upper2),float(c))
print("base, empty-event gain, total",float(base),float(extra),float(base+extra))
assert base+extra>F('.034')
assert upper1 < F('.06736') and upper2 < F('.02592')
assert c > F('1.66118') and price > F('.05956')
assert base+extra > F('.03509')
