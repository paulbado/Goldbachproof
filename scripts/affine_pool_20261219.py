"""Certified bounds for the affine composite pool. Python 3 and NumPy."""
from fractions import Fraction as Q
import numpy as np
if not __debug__:
    raise RuntimeError("Enable assertions")

# Directed trapezoids as in signed_pair_deficits_20261219.py.
H, S, end = 7200, 10**13, 53
n = H*end
err = -(-S//(2*H**3))
grid = np.arange(H,n-H,dtype=np.int64)
def tab(upper):
    r = np.zeros(n+1,dtype=np.int64)
    r[H:] = S
    C, E = 2*r, np.zeros_like(r)
    refs = {k:np.zeros_like(r) for k in (5,6)}
    for j in range(2,end+1):
        a = grid[(j-2)*H:]
        b = r[(j-1)*H:n-H]
        c = r[(j-1)*H+1:n-H+1]
        if upper:
            inc = -((-b)//(2*a))-((-c)//(2*(a+1)))+err
        else:
            inc = np.maximum(0,b//(2*a)+c//(2*(a+1))-err)
        assert not inc.size or (inc.min()>=0 and int(inc.max())*n<2**63)
        r = np.zeros_like(r)
        r[j*H+1:] = np.cumsum(inc)
        assert r.max()<=100*S and 2*end*100*S<2**63
        if j%2: C += 2*r
        else: E += 2*r
        for k in refs:
            if j<=k: refs[k] += r
    return C,E,refs,(C+E)//2
cu,eu,ru,tu=tab(True)
cl,el,rl,tl=tab(False)
i0=47*H//5
def value(b,i):
    return Q(int(b[i]),S)
C0,C1=value(rl[5],i0),value(ru[5],i0)
assert Q('4.27') < C0 <= C1 < Q('4.28')
print("Exceptional mass",float(C0),float(C1))
assert value(tl,27*H//2)>Q('7.57')
assert 1-Q('4.25')/Q('6.57')>Q('.35')
for k,x,p in [(5,40,'18.926'),(5,25,'12.329'),(6,53,'26.968'),(6,28,'14.472')]:
    print(k,x,p,float(value(rl[k],x*H)),float(value(ru[k],x*H)))
    assert Q(p)<value(rl[k],x*H)<=value(ru[k],x*H)<Q(p)+Q('.002')
# On a cell [i/H,j/H], upper-bound the active multiplier at the left.
up=[]; low=[]; two=[]
for i in range(H,i0,6):
    j=i+6
    rlo,rhi=value(tl,i),value(tu,j)
    delta=1-value(rl[5],i)/C1
    assert 0<=delta<=1
    up.append(value(cl,max(H,41*i//100))*100/41-rhi-Q('2.125')*delta)
    if 41*j>200*H:
        low.append(rlo-delta-value(eu,-(-41*j//100))*100/41)
    two.append(8-rhi-Q('4.25')*delta)
for v,bound in [(up,'.06'),(low,'.15'),(two,'2.6')]:
    print("Margin",float(min(v)))
    assert min(v)>Q(bound)

a=Q('1.3355')
k=Q(5,3)
K=Q('1.68')
b=Q(2,3)
f=(6-k-3*b)/6
assert max(1-b,f+max(0,(k-2*b)/18,(2*b-k)/18,
                      (8*k-15*b)/246,(15*b-7*k)/246))<Q('.41')
assert 1/(2-K)==Q('3.125') and K/(2-K)==Q('5.25')
# Signed tests, with at most 76 units of mass in the entire enlarged pool.
m=1-a/2
assert (m-a*Q('.001'))*(1-Q('.001'))/(2-k)>Q('.53')
assert 1-a*(K/2-Q('.5'))-Q('.001')/(2-K)-a*Q('.001')>Q('.53')
assert (1+a/2)/(2-K)+Q('3.125')*a+76*a <10**6
# Original J and the cost at the prime law. Upper box sums, mesh 1/200.
n=200
J=Q(0)
for i in range(n//2,n):
    for j in range(n//2,n):
        if Q(i+j,n)<=K:
            J+=max(Q(1,3),1-a*(k-Q(i+j+2,n)))/(2*i*j)
assert J<Q('.14')
assert 1-a*(k-1)<Q('.11') and k-1/a>Q('.917')
T=m-Q('3.125')*Q('.083')*Q('.11')/Q('.917')
assert T>Q('.30')
R=Q('14.472')*J+Q('12.496')*Q('.573')*Q('.36')**2/2
assert T-Q('1.002')*J>Q('.06')*R
print("J upper, T lower, R upper",float(J),float(T),float(R))
# Lower sums at H=(.68,.90) with any prescribed extra total z<=.001.
assert a*(k-Q('.90'))>1
assert 1-a*(K-2*Q('.68'))>Q('.55')
assert Q('.90')+Q('.76')+Q('.001')<k
assert Q('.08')/Q('.76')>Q('.10')
assert 4*(1-Q('.001')/Q('.68')/Q('.0275'))>Q('3.78')
assert Q('.22')/Q('.68')<Q('.324')
assert (Q('3.78')-Q('1.002')-Q('.25'))*Q('.0275')>Q('.02')*Q('.324')
lo,hi=68*n//100,90*n//100
degree=[]
for i in range(lo,hi):
    degree.append(sum((1-a*(K-Q(i+j,n)))*3*Q(i+j,n)/(j+1)
                      for j in range(lo,hi) if Q(i+j+2,n)+Q('.001')<=k))
h=sum(Q(1,i) for i in range(lo,hi))
assert h<Q('.282')
q=sum(t/(i+1) for i,t in enumerate(degree,lo))/(2*h)
assert q>Q('.435') and min(degree)>Q('.51')
assert Q('.51')-Q('1.002')*h>Q('.06')+Q('.25')*h
assert Q('.435')-Q('1.002')*h/2>Q('.06')+Q('.25')*h/2+Q('.01')*h
print("Degree, internal ratio",float(min(degree)),float(q))
print("All comparisons passed.")
