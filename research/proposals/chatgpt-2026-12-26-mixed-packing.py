"""Exact mixed moment and Bernstein certificates. Python 3, assertions enabled."""
from fractions import Fraction as F
from math import comb

mon=[(0,0),(0,1),(0,2),(1,0),(1,1),(2,0),(2,1),(3,0),(4,0)]
coeffs=[
("1.69",[-.01422,.37993,-2.53649,-4.96331,31.05311,29.22653,-87.93033,-3.11109,-58.73943]),
("1.71",[-.0067,.23726,-2.09807,-4.4137,26.64764,22.00515,-68.178,6.64645,-50.62635]),
("1.73",[-.00122,.08169,-1.35795,-3.46766,20.1234,15.22356,-45.95332,6.44471,-30.37439]),
("1.75",[-.00035,.03374,-.79752,-2.44355,12.94564,9.87432,-25.03617,2.99897,-13.51583])]
def mat(co, a,b,cap):
    # f(s*t,s*(1-t)) on s=a+(b-a)*u
    p=[[F(0) for _ in range(5)] for _ in range(5)]
    p[0][0]=-cap
    for (i,j),w in zip(mon,co):
        d=i+j
        for k in range(d+1):
            for l in range(j+1):
                p[k][i+l]+=w*comb(d,k)*a**(d-k)*(b-a)**k*comb(j,l)*(-1)**l
    return [[sum(p[i][j]*F(comb(k,i),comb(4,i))*F(comb(l,j),comb(4,j)) for i in range(k+1) for j in range(l+1)) for l in range(5)] for k in range(5)]
def split(v):
    rows=[list(v)]
    for i in range(4):
        rows.append([(x+y)/2 for x,y in zip(rows[-1],rows[-1][1:])])
    return [r[0] for r in rows],[r[-1] for r in reversed(rows)]
def halves(M,axis):
    if axis==0:
        L,R=zip(*(split(v) for v in zip(*M)))
        return list(zip(*L)),list(zip(*R))
    L,R=zip(*(split(v) for v in M))
    return L,R
def check(M,d=0):
    if max(map(max,M))<=0:return 1
    if d==24 or max(M[0][0],M[0][-1],M[-1][0],M[-1][-1])>0:return 0
    a,b=halves(M,d%2)
    i=check(a,d+1)
    if not i:return 0
    j=check(b,d+1)
    return i+j if i and j else 0
def mom(a,b,n):
    M=[F(1)]
    for k in range(1,n+1):M.append(sum(comb(k-1,j-1)*(b**j-a**j)/j*M[k-j] for j in range(1,k+1)))
    return M
assert __debug__
for (K,row),lower,claimed in zip(coeffs,['.1168','.0786','.0463','.0220'],['.1099','.0716','.0391','.0146']):
    K=F(K);c=K-F('1.499985')
    co=[F(str(q)) for q in row];co[0]-=F('.0008')
    v=F('.1248');g=F('.2495');h=F('.99999')
    assert g+K<2*h and g<h/2 and 4*v<F(1,2) and 2*v+g<F(1,2) and 2*g<F(1,2)
    m,n=mom(F(0),v,4),mom(v,g,2)
    E=sum(w*m[i]*n[j] for w,(i,j) in zip(co,mon))
    x,y=check(mat(co,F(0),c,0)),check(mat(co,c,K,1))
    assert x and y and E>F(lower)
    tail=8/h*(1/(1+h-K)-1/(2-K))
    assert F(lower)-tail-F('.000541')-F('.0005')-F('.005')>F(claimed)
    print(K,'Bernstein boxes',x+y,'moment',float(E),'tail',float(tail),'anchors >',claimed)
# Independent numerical stress test of the polynomial on its entire domain.
from random import Random
rng=Random(261226)
for K,row in coeffs:
    K=float(K);c=K-1.499985
    for _ in range(25000):
        s=rng.uniform(0,K);t=rng.random();x=s*t;y=s*(1-t)
        value=sum(w*x**i*y**j for w,(i,j) in zip(row,mon))-.0008
        assert value<=(1 if s>c else 0)
print('100000 random domain tests passed')
