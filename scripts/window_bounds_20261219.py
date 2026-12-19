"""Rational upper and lower sums for cofactor windows. No float in comparisons."""
from fractions import Fraction as Q
from math import isqrt

D = 10**12
N = 60000
assert N % 300 == 0
A = 94*N//100


def log_bounds(a,b):
    """Bounds for D*log(a/b) when b <= a <= 2b."""
    assert b <= a <= 2*b
    y = D*(a-b)//(a+b)
    y2 = y*y//D
    p = y
    z = 0
    for k in range(16):
        z += 2*p//(2*k+1)
        p = p*y2//D
    # In units 1/D each power is low by <2, each summand by <5.
    # 2 D (1/3)^33/(33*(1-1/9)) < 1.
    return z,z+81


def g_bounds(i):
    v = N+i
    a,b = (2*v-N,N) if 2*i <= N else (N,i)
    l,h=log_bounds(a,b)
    return l*N//v,h*N//v+1


G = [g_bounds(i) for i in range(N+1)]


def U_floor(g, num, den):
    """Floor of 16D times min_j 4*(num/den)*(g/D)^2/j+(j+1)/16."""
    t=64*num*g*g
    j=max(1,isqrt(t//(den*D*D)))
    return min(t//(den*D*k)+(k+1)*D for k in (j,j+1))


def measure(k,m=None,linear=False):
    assert 5*N//3 <= k <= 2*N
    ll=hh=0
    for i in range(k-N):
        g0=min(G[i][0],G[i+1][0])
        g1=max(G[i][1],G[i+1][1])
        v=N+i
        w0=max(3*(v-A),k-A)
        w1=max(3*(v+1-A),k-A)
        if linear:
            l = U_floor(g0,2*N,N-k+v+1)
            h = U_floor(g1,2*N,N-k+v)+1
        elif m is None:
            l,h=16*g0,16*g1
        else:
            l = U_floor(g0,m.numerator,m.denominator)
            h = U_floor(g1,m.numerator,m.denominator)+1
        ll += w0*l
        hh += w1*h
    return Q(ll,48*N*N*D), Q(hh,48*N*N*D)


def B(k):
    return Q('.20506')+Q('.97')*(Q(k,N)-Q(5,3))


def window_check():
    for end,ratio in [(Q(5,3),Q('4.05')),(Q('1.82'),Q(8)),(Q('1.89'),Q(10)),
                      (Q('1.95'),Q(12)),(Q('1.99'),Q(14))]:
        assert (N*end).denominator==1
        k=int(N*end)
        # sqrt(ratio)*g(end) <= .525
        assert ratio*Q(G[k-N][1],D)**2<=Q('.525')**2
        lo,hi=measure(k,ratio)
        print('K, multiplier, lower margin',end,ratio,float(B(k)-hi))
        assert B(k)-hi>Q('.00020')
    k=5*N//3
    assert measure(k,Q('4.07'))[0]>B(k)
    l,h=measure(k)
    m0,m1=(B(k)/h)**2,(B(k)/l)**2
    print('long-window limits',float(m0),float(m1))
    assert Q('4.871')<m0<m1<Q('4.874')
    l,h=measure(k,linear=True)
    print('one-prime profile',float(l),float(h))
    assert h<Q('.1703')

if __name__=='__main__':
    window_check()


def sector(k,b=681,n=12000):
    """k and b are multiples of n and of 1000 respectively, with k passed as a fraction."""
    assert n % 3000 == 0 and (n*k).denominator==1
    k=int(k*n)
    b=b*n//1000
    mid=48*n//100
    z0=55*n//100
    z=1164*n//1000
    delta=3*z-2*k
    scale=10**16
    def up(x,y):
        return (x*scale+y-1)//y
    l=sum(up(8*(i-mid),(6*n-7*i)*i) for i in range(z0+1,3*n//5+1))
    l+=sum(up(28*(i-mid),(14*n-k-10*i)*i) for i in range(3*n//5+1,b+1))
    h=sum(up(16*(i-2*mid),(5*n-k-2*i)*i) for i in range(2*mid+1,n+1))
    m=0
    for u in range(n//2,z//2):
        den=delta*(3*n-k-2*u-2)*u
        p=u+1-mid if u<z0 else 0
        for v in range(u,b):
            r=p+(v+1-mid if v<z0 else 0)
            if not r and u+v>=z:
                break
            w=max(2*r*delta,r*delta+2*mid*max(z-u-v,0))
            m+=up(w if u==v else 2*w,den*v)
    gap=Q(k-2*mid-n//2,n)-Q(l+h+m,scale)
    print('sector k,b, upper costs, gain',k/n,b/n,l/scale,h/scale,m/scale,float(gap))
    return gap

if __name__=='__main__':
    for k in [Q(5,3),Q('1.68')]:
        assert sector(k)>Q('.00125')
    for k in [Q(5,3),Q('1.67')]:
        assert sector(k,675)>Q('.0119')
        assert sector(k,671)>Q('.0181')

if __name__=='__main__':
    c2=Q(149,150)
    for p in range(3,151):
        if all(p%q for q in range(2,p)):
            c2*=1-Q(1,(p-1)**2)
    assert c2>Q(40,61)


def truncate(k):
    """Original A4 with d <= P^.499."""
    r=Q(k-A,N)
    cut=499*N//1000
    z=k-cut
    assert z%2==0 and Q(cut,N)>2*r/3
    L=0
    for i in range(N//2,z//2):
        loghi=log_bounds(z-i,i)[1]
        den=(i+1)*(3*N-k-2*(i+1))
        L+=(4*N*loghi+den-1)//den
    loss=r*Q(L,3*D)
    j=2*r**2/9+Q(cut,N)*r/3
    d=20*r**3/81+Q(cut,N)*r**2/9
    return B(k)-loss,j,d

if __name__=='__main__':
    k0=5*N//3
    b0=truncate(k0)[0]
    for K,target in [('1.67','.357'),('1.675','.330'),('1.68','.300')]:
        k=int(Q(K)*N)
        b,j,d=truncate(k)
        assert min(b,b0)>j/16
        value=4*(min(b,b0)-j/16)**2/d-Q('.499')/64
        print('A4 below square root',K,float(value))
        assert value>Q(target)
    x=k0-N
    y=x-499*N//1000
    assert G[x][1]<G[y][0]
    ref=Q(4*sum(max(G[i][1],G[i+1][1])**2 for i in range(y,x)),N*D**2)
    assert ref<Q('.273')
    print('geometric integral below square root',float(ref))
