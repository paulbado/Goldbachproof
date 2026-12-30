"""Exact rational margins for mixed-product hybrid LS and shifted derivative bounds.
The analytic inequalities are proved in the companion; arithmetic checks do not prove them.
"""
from itertools import product
from fractions import Fraction as F
p=lambda x:max(0,x)
K0,K1=F(5,3),F('1.68')
lam,alpha,eps,delta=map(F,('.159','.002','.00001','.00005'))
bands=[
    (*map(F,('1.295','1.350','.580','.610','.55')),1),
    (*map(F,('1.350','1.397','.627','.665','.62')),1),
    (*map(F,('1.397','1.414','.628','.690','.62')),2),
]
for s0,s1,u0,u1,theta0,j in bands:
    corners=list(product((K0,K1),(s0,s1),(u0,u1)))
    tmin,tmax = s0-u1,s1-u0
    wmin,wmax = K0-s1,K1-s0
    Gmax=max(p((K-1-u)/2) for K,s,u in corners)
    # For a+x>=alpha, the four branches of the exact mixed exponent,
    # with theta<=h+eps, are all strictly negative.
    mix=max(-alpha,(K1-1+eps-tmin)/2,(tmax-1+eps)/2,K1/2-1+lam+eps)
    assert mix <= -F('.00099')
    # For a+x<alpha: AB hybrid Cauchy branch h-s/2+a <= (h-u)/2.
    assert max(K-1+eps+u+2*alpha-s for K,s,u in corners)<0
    # For theta<=theta0, E_C=-a because the other branches are below -alpha.
    assert (theta0-u0)/2 < -alpha
    assert theta0-(s0/2)+alpha < -alpha
    zmin=wmin-alpha
    low_period=zmin-alpha-F('.15')
    low_second=min(zmin-alpha-F('.42')/2,F('.15')/2)
    assert low_period>F('.09') and low_second>F('.03')
    # One difference in .42<=theta<=theta0, save at least .003.
    g=F('.003')
    low1=3*zmin-theta0-alpha-6*g
    low2=F('.42')-wmax-2*g
    low3=zmin-alpha-2*g
    assert min(low1,low2,low3)>0
    # For theta>=theta0 and a+x<alpha use g=G+eps+delta, avoiding
    # need for x-adaptivity. With x<=alpha this costs fixed alpha in z.
    a=alpha
    # Use sharper joint bounds: 3x+a<=3alpha; 4x+2a<=4alpha.
    # G=(h-u)_+/2; convex G means the first affine-minus-G has vertex min.
    if j==1:
        m1=min(3*(K-s)-(K-1)-6*p((K-1-u)/2) for K,s,u in corners)-3*alpha-7*eps-6*delta
        m2=theta0-wmax-2*(Gmax+eps+delta)
        m3=wmin-alpha-2*(Gmax+eps+delta)
    else:
        m1=min(4*(K-s)-(K-1)-14*p((K-1-u)/2) for K,s,u in corners)-4*alpha-15*eps-14*delta
        m2=theta0-2*wmax-2*(Gmax+eps+delta)
        m3=wmin-alpha-4*(Gmax+eps+delta)
    assert min(m1,m2,m3)>0
    print('band',str(s0),str(s1),str(u0),str(u1),'mixed',mix,
          'high derivatives',m1,m2,m3,'low derivatives',low1,low2,low3)

# Strict inside rectangles for each field and each band; avoid boundary effects.
cap=2/lam
for name,A,B,al,be,f in [('original',F('.501'),F('.647'),F('1.295'),F('1.414'),F('.875')),
                      ('translated',F('.501'),F('.6454'),F('1.291'),F('1.4099'),F('.866'))]:
    rho=f/((B-A)*(be-al)); total=F(0)
    print(name,'rho',rho,'cap',cap)
    pad=F('.0001')
    for s0,s1,u0,u1,_,_ in bands:
        xl=max(A,u0)+pad;xh=min(B,u1)-pad
        yl=max(al,s0)+pad;yh=min(be,s1)-pad
        if xl>=xh or yl>=yh: continue
        assert xh*2<yl
        # u(s-u) increasing in u,s on each rectangle.
        pmin=xl*(yl-xl)
        d=(xh-xl)*(yh-yl)*(rho-cap/pmin)
        assert d>0
        total+=d
        print(' subbox',xl,xh,yl,yh,'ratio',float(rho*pmin),'excess',d,float(d))
    print('TOTAL',total,float(total))
    if name=='original': assert total>F('.06136')
    else: assert total>F('.05750')
