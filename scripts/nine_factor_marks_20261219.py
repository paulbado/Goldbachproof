"""Exact integer enclosures for a positive test on three through nine factors."""
if not __debug__:
    raise RuntimeError("Enable assertions")
import numpy as np
# Signed int64 suffices. C, E are at most 6*S on the sieve grid, so
# the product with D is below 1.1e18. The tail bounds are below 10*S.
# Cumulative prices use fewer than 1000 cells, each with cost below 10*S
# in absolute value. The final outer sum is at most 1000*51*S.
S=10**11
D=1800000
A,B,T=600,2000,2000
assert D%(6*A)==D%(6*B)==D%T==0
def up(a,b):
    return -(-a//b)
# Sieve functions.
n=80000
def sieve(upper):
    C=[2*S]*(9*n+1)
    E=[0]*(9*n+1)
    for j in range(2*n+1,9*n+1):
        q=j-n
        if upper:
            C[j]=C[j-1]+up(E[q],q-1)
            E[j]=E[j-1]+up(C[q],q-1)
        else:
            C[j]=C[j-1]+E[q-1]//q
            E[j]=E[j-1]+C[q-1]//q
    return np.array(C,dtype=np.int64),np.array(E,dtype=np.int64)
C,E=sieve(False)
CU,EU=sieve(True)
assert CU.max()<=6*S and EU.max()<=6*S
R=up(CU+EU,2)
main=up(CU[-1],9)
print('ordinary bound',main/S)
assert main*1000000 < 561465*S
# Tail counts for Omega(m)>=9.
H=5000
def rough(upper):
    m=80*H
    r=[0]*H+[S]*(m-H+1)
    tail=[0]*(m+1)
    for j in range(2,81):
        nr=[0]*(m+1)
        run=0
        for i in range(j*H+1,m+1):
            run+=up(r[i-H],i-H-1) if upper else r[i-H-1]//(i-H)
            nr[i]=run
            if j>=9:
                tail[i]+=run
        r=nr
    assert max(tail)<10*S
    return np.array(tail,dtype=np.int64)
hi=rough(True)
lo=rough(False)
# h and z in units of 1/2000. The first entry of each row gives h.
# Columns 0,...,46 correspond to the 47 u cells of width .01.
PARAMS=np.array([
[66, 66, 66, 66, 66, 66, 66, 66, 66, 63, 60, 57, 53, 50, 46, 43, 39, 35, 32, 31, 30, 31, 35, 36, 37, 37, 41, 47, 46, 44, 43, 42, 41, 40, 39, 40, 39, 36, 36, 35, 35, 35, 38, 42, 42, 42, 42],
[66, 66, 66, 66, 66, 66, 66, 66, 65, 62, 59, 55, 52, 49, 45, 42, 38, 34, 31, 31, 30, 36, 36, 37, 37, 38, 48, 47, 46, 44, 43, 42, 41, 40, 39, 38, 38, 37, 35, 35, 35, 34, 38, 42, 42, 42, 42],
[64, 64, 64, 64, 64, 64, 64, 64, 64, 61, 58, 54, 51, 48, 44, 40, 37, 33, 32, 31, 31, 37, 37, 36, 38, 41, 49, 47, 46, 43, 43, 42, 41, 40, 38, 37, 37, 37, 36, 36, 36, 39, 38, 42, 42, 42, 42],
[64, 64, 64, 64, 64, 64, 64, 64, 63, 60, 57, 53, 50, 46, 43, 39, 35, 32, 31, 30, 36, 36, 37, 37, 38, 49, 48, 46, 45, 43, 42, 41, 39, 39, 38, 38, 38, 36, 36, 35, 35, 41, 42, 42, 42, 42, 42],
[64, 64, 64, 64, 64, 64, 64, 64, 62, 59, 56, 52, 49, 45, 42, 38, 34, 32, 32, 31, 37, 37, 37, 38, 39, 49, 48, 46, 45, 43, 42, 41, 38, 38, 38, 38, 37, 37, 36, 36, 38, 41, 38, 39, 42, 42, 42],
[64, 64, 64, 64, 64, 64, 64, 64, 61, 58, 54, 51, 48, 44, 40, 37, 33, 32, 31, 35, 36, 37, 37, 38, 46, 48, 47, 45, 44, 42, 41, 40, 39, 39, 39, 37, 37, 37, 36, 36, 40, 41, 38, 39, 42, 42, 42],
[64, 64, 64, 64, 64, 64, 64, 63, 60, 57, 53, 50, 46, 43, 39, 35, 31, 32, 31, 37, 37, 37, 38, 39, 49, 48, 47, 45, 44, 41, 40, 39, 39, 39, 39, 38, 37, 37, 37, 41, 40, 41, 38, 39, 42, 42, 42],
[62, 62, 62, 62, 62, 62, 62, 62, 59, 56, 52, 49, 45, 42, 38, 34, 33, 33, 37, 37, 36, 37, 37, 40, 48, 47, 46, 44, 43, 41, 40, 38, 40, 40, 38, 38, 37, 37, 37, 41, 42, 41, 42, 42, 42, 42, 42],
[62, 62, 62, 62, 62, 62, 62, 61, 58, 55, 51, 48, 44, 40, 37, 33, 33, 32, 36, 37, 37, 38, 38, 50, 48, 47, 46, 43, 42, 40, 39, 39, 39, 39, 38, 38, 38, 38, 40, 41, 42, 42, 42, 42, 42, 42, 42],
[60, 60, 60, 60, 60, 60, 60, 60, 57, 53, 50, 46, 43, 39, 35, 32, 33, 37, 37, 37, 38, 37, 40, 49, 47, 46, 45, 43, 42, 39, 38, 39, 39, 39, 38, 38, 38, 40, 41, 41, 42, 42, 42, 42, 42, 42, 42],
[60, 60, 60, 60, 60, 60, 60, 59, 56, 52, 49, 45, 42, 38, 34, 33, 33, 36, 37, 37, 38, 38, 42, 49, 46, 45, 44, 42, 41, 39, 39, 39, 40, 39, 39, 39, 37, 42, 41, 41, 42, 42, 42, 42, 42, 42, 42],
[60, 60, 60, 60, 60, 60, 60, 58, 55, 51, 48, 44, 40, 36, 33, 34, 36, 37, 37, 38, 39, 39, 49, 48, 46, 45, 44, 41, 40, 39, 39, 39, 39, 39, 39, 39, 40, 42, 41, 41, 42, 42, 42, 42, 42, 42, 42],
[60, 60, 60, 60, 60, 60, 60, 57, 54, 50, 46, 43, 39, 35, 32, 35, 37, 36, 37, 37, 38, 40, 48, 47, 45, 44, 43, 41, 40, 40, 40, 40, 38, 39, 38, 40, 41, 42, 41, 41, 42, 42, 38, 39, 42, 42, 42],
[60, 60, 60, 60, 60, 60, 59, 56, 52, 49, 45, 42, 38, 34, 34, 36, 37, 37, 38, 38, 39, 41, 48, 47, 45, 44, 42, 40, 39, 40, 40, 39, 39, 39, 40, 43, 44, 42, 41, 41, 43, 42, 38, 39, 42, 42, 42],
[58, 58, 58, 58, 58, 58, 58, 55, 51, 48, 44, 40, 37, 33, 36, 37, 38, 38, 37, 39, 38, 48, 47, 46, 44, 43, 42, 39, 39, 39, 39, 39, 39, 39, 41, 43, 44, 42, 43, 42, 43, 42, 38, 39, 42, 42, 42],
[58, 58, 58, 58, 58, 58, 57, 54, 50, 47, 43, 39, 35, 34, 36, 36, 37, 38, 38, 39, 39, 48, 47, 46, 43, 42, 41, 40, 40, 40, 39, 40, 40, 40, 44, 43, 44, 42, 43, 42, 43, 42, 38, 39, 42, 42, 42],
[58, 58, 58, 58, 58, 58, 56, 53, 49, 46, 42, 38, 34, 37, 37, 37, 38, 38, 37, 40, 47, 47, 46, 45, 43, 42, 40, 39, 39, 39, 39, 39, 40, 42, 45, 43, 44, 42, 43, 42, 43, 42, 43, 39, 42, 42, 42],
[58, 58, 58, 58, 58, 58, 55, 52, 48, 45, 41, 37, 34, 37, 36, 37, 37, 38, 38, 39, 49, 48, 45, 44, 42, 41, 40, 40, 40, 39, 39, 39, 41, 44, 45, 43, 44, 42, 43, 42, 43, 42, 43, 39, 42, 42, 42],
[56, 56, 56, 56, 56, 56, 55, 51, 47, 44, 40, 36, 36, 37, 37, 38, 38, 39, 39, 40, 48, 47, 45, 44, 41, 40, 40, 40, 40, 39, 40, 40, 42, 44, 45, 43, 44, 42, 43, 42, 43, 42, 43, 40, 42, 42, 42],
[56, 56, 56, 56, 56, 56, 54, 50, 47, 43, 39, 37, 37, 38, 36, 37, 38, 38, 39, 46, 48, 46, 44, 43, 41, 41, 39, 39, 39, 39, 39, 39, 45, 44, 45, 43, 44, 42, 43, 42, 43, 42, 43, 40, 42, 42, 42]
],dtype=np.int64)
assert PARAMS.shape==(20,47) and PARAMS.min()>=25 and PARAMS.max()<=80

def bounds(k):
    # K endpoints and exponent grids, in units of 1/D
    km=(k-1)*(D//A); kp=k*(D//A)
    t=np.arange(B//2+1,B+1,dtype=np.int64)[:,None]*(D//B)
    w=D-t
    a=(5*D-kp-2*t)//6
    raw=a+w//6
    zz=PARAMS[(k-1-5*A//3)//(A//60)]
    h=int(zz[0])
    i=np.arange(h+1,47*T//100+1,dtype=np.int64)[None,:]
    u=i*(D//T)
    z=zz[(i-1)//(T//100)]
    assert z.max()<=h
    # delta_m(s) = min (b-c*s)/e, in units 1/D.
    ds=[(km+D-3*t,1,18),(2*km+2*D-5*t,2,66),
        (km-D,0,24),(5*km-D-8*t,-1,66),(5*km-D-8*t-3*(D//25),2,48)]
    md=10*D
    lm=10*D
    for b,c,e in ds:
        md=np.minimum(md,(b-c*w)//e)
        lm=np.minimum(lm,(6*(e*(a-u)+b))//(5*e+6*c))
    lm=np.minimum(lm,raw+md-u)
    # p on b side for dual-modulus estimate
    dp=np.minimum(md,(km-t-D+raw-u)//5)
    lb=np.where(u<=w,raw+np.maximum(0,dp)-u,-D)
    # p on r side for dual-shifts estimate
    gain=np.maximum(0,(2*(t-D//B)-kp)//18)
    lr=np.minimum(raw+gain-u,6*(a+gain-u)//5)
    ell=np.maximum(np.maximum(lr,lm),np.maximum(lb,w-u))
    d=np.maximum(w,raw+np.maximum(md,gain))
    assert d.max()<=D//2
    # Initial gap.
    jj=np.minimum(9*n,(d*n)//(h*(D//T)))
    assert jj.min()>=5*n
    initial=up((CU[jj]-E[jj])*D,d)
    # Reference mass to remove per p cell, enlarged for all t.
    su=up((T-i+1)*H,z)
    sl=((T-i)*H)//z
    pu=up((T-i+1)*H,i-1)
    pl=((T-i)*H)//i
    tail_hi=up((hi[su]-lo[pl])*T,(i-1)*(T-i))
    tail_lo=np.maximum(0,(lo[sl]-hi[pu])*T//(i*(T-i+1)))
    assert np.all(tail_hi>=tail_lo)
    # Ordinary and conditional price less the reference on this tail.
    valid=np.logical_and.accumulate(ell>2*z*(D//T),axis=1)
    j=np.maximum(2*n,np.minimum(9*n,(ell*n)//(z*(D//T))))
    cost=up((main-E[j]*n//j)*T,z*(i-1))-tail_lo
    assert np.max(np.abs(cost))<10*S
    vals=np.cumsum(cost,axis=1)+R[np.minimum(9*n,up(T*n,i))]
    valid &= (9*i>=T)
    vals[~valid]=100*S
    ids=np.argmin(vals,axis=1)
    prices=vals[np.arange(B//2),ids]
    assert prices.max()<50*S
    ends[k]=h+1+ids
    total=int((prices+initial[:,0]).sum())
    ts=int(tail_hi[:,:int(ids.max())+1].sum())
    val=(2*k-2-A)*S//(2*A)-up(total,B)-up((2*k-A)*ts,2*A)
    return val,k
ends={}
res=[bounds(k) for k in range(5*A//3+1,2*A+1)]
print('first height, lower bound',res[0][0]/S)
print('minimum lower bound and height endpoint',min(res)[0]/S,min(res)[1]/A)
assert res[0][0]*1000>31*S
assert min(res)[0]*1000>9*S
