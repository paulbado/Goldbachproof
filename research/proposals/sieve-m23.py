"""Rational certificates for a two-variable triple cap. Standard library only."""
from fractions import Fraction as Q


def log_bounds(x):
    if x<1:
        l,u=log_bounds(1/x)
        return -u,-l
    y=(x-1)/(x+1)
    l=2*sum(y**i/i for i in range(1,41,2))
    return l,l+2*y**41/(41*(1-y*y))

def logterm(c,x):
    return c*log_bounds(x)[c>=0]

def primitive(a,lo,hi,c,A,B,upper=True):
    # integral (a-t)c/(t(A-Bt)), upper or lower
    r=1 if upper else -1
    return r*c*(logterm(r*a/A,hi/lo)+logterm(r*(Q(1,B)-a/A),(A-B*hi)/(A-B*lo)))

def angular(a,kind):
    if kind=='MV':
        return primitive(a,Q(1,2),a,2,1,1)
    if kind=='Pouly':
        assert a < Q('.6')
        return primitive(a,Q(1,2),a,4,4,5)
    ans=primitive(a,Q(1,2),a,8,6,7)
    if kind=='Iw':
        return ans
    assert kind=='Xi'
    eps=Q(1,10**5)
    bands=[(Q(1,2),Q(34,67)-eps,240,184,217),
           (Q(34,67)-eps,Q(12,23),8,5,5),
           (Q(12,23),Q(32,61)-eps,32,32,43),
           (Q(32,61)+eps,Q(8,15),24,16,17),
           (Q(8,15),Q(7,13)-eps,48,40,49),
           (Q(7,13)+eps,Q(6,11),16,11,12),
           (Q(6,11),Q(4,7)-eps,32,28,35)]
    for lo,hi,c,A,B in bands:
        if lo<a:
            hi=min(hi,a)
            ans+=primitive(a,lo,hi,c,A,B)-primitive(a,lo,hi,8,6,7,False)
    return ans

# K, a, r, b(w) at w=j*r/5, interpolated before freezing at each mesh point
small=(Q('.568'),Q('.081'),[650,715,770,920,980,825])
broad=(Q('.576'),Q('.080'),[600,667,720,830,915,735])
mv=(Q('.562'),Q('.096'),[650,720,810,970,1130,890])
pouly=(Q('.572'),Q('.071'),[665,712,786,957,980,820])
K0=Q(5,3)
K1=Q('1.6687')
K2=Q('1.68')

def bound(K,pars,kind="Iw",n=5000,keep=Q(0),base=None):
    a,r,vals=pars
    start=keep*n
    assert start.denominator==1
    start=int(start)
    # L=1/(3a-K+r); f<=lambda for w>=r using b=L
    L=1/(3*a-K+r)
    A=int(n*a)
    R=int(n*r)
    assert n*a==A and n*r==R and 0<r<Q('.18')
    scale_b=(3*a-base+r)*L if base is not None else Q(1)
    p,q=L.numerator,L.denominator
    h,g=K.numerator,K.denominator
    single=angular(a,kind)*L
    d=100*R*scale_b.denominator
    scale=10**18
    # All F values are integers divided by y.
    y=3*g*n*d*q
    lam=[3*g*d*p*max(0,A-i) for i in range(n//2,int(Q('.68')*n)+1)]
    acc=0
    for j in range(start,R):
        z,x=divmod(j*5,R)
        b=(vals[z]*(R-x)+vals[z+1]*x)*scale_b.numerator
        # 1/3+(b/d)((K-w)/3-t)-L(a-t)_+
        c0=y//3+b*q*(h*n-g*j)
        c1=b*q*3*g
        i=n//2
        left=max(0,c0-c1*i-lam[0])
        for k in range(1,len(lam)):
            right=max(0,c0-c1*(i+1)-lam[k])
            # The joint density is increasing in t and w on the rectangle
            # for the density, use the upper right corner (trapezoid for F).
            if left or right:
                num=4*n*(left+right)*scale
                den=y*(i+1)*(n-i-j-2)**2
                acc+=(num+den-1)//den
            elif i>=A:
                break
            left=right
            i+=1
    return single,Q(acc,scale)

def deficit(K,b,u,z):
    half=Q(1,2)
    A=6-K
    M=2*u-2*(half-u)*log_bounds(half/(half-u))[0]
    G=12*(logterm(z/A,z)+logterm((1-3*z/A)/3,(A-3*z)/(A-3)))
    return z*(1-b)+(K-u)*b+M+G-(K-half)

def checks():
    assert deficit(K1,Q('.31'),Q('.072'),Q('.92'))<0
    for K,pars,kind,claim in [(K0,small,'Iw','.1836'),(K0,small,'Xi','.1820'),
                              (K1,small,'Iw','.1869'),(K1,small,'Xi','.1851'),
                              (K2,broad,'Iw','.2044'),(K2,broad,'Xi','.2025'),
                              (K0,mv,'MV','.2102'),(K0,pouly,'Pouly','.1628')]:
        f,s=bound(K,pars,kind)
        print('K, cap, angular, residual, total',float(K),kind,float(f),float(s),float(f+s))
        assert f+s<Q(claim)
    u,z,smallw=Q('.0687'),Q('.9187'),Q('.0004')
    g=Q('.125')-u
    assert g==Q('.975')-z
    assert 1-(K0-u-z)/g<0
    assert 12*(1-z)**2/(2*z*(3-K2)**2)<Q('.025')
    b=Q('.31')
    D=deficit(K0,b,u,z)
    assert deficit(K1,b,u,z)<0
    tiny=2*log_bounds(Q('.5')/(Q('.5')-smallw))[1]
    for kind in ('Iw','Xi'):
        c0=sum(bound(K0,small,kind,keep=smallw,base=K0))
        c1=sum(bound(K1,small,kind,keep=smallw,base=K0))
        print('kept triples',kind,float(c0),float(c1))
        assert c1>c0 and (c1-c0)/(K1-K0)<Q('.665')/g
        lower=b-c0-tiny-D/g
        print('D, D/g, tiny, lower fraction',float(D),float(D/g),float(tiny),float(lower))
        assert lower > Q('.10117' if kind=='Iw' else '.10283')
        for t,u1,z1,g1,iw,xi in [
            ('.6229','.0687','.9187','.0563','.10117','.10283'),
            ('.6400','.0647','.9159','.0460','.0923','.0940'),
            ('.6500','.0628','.9149','.0389','.0835','.0852'),
            ('.6600','.0599','.9133','.0334','.0702','.0718'),
            ('.6667','.0571','.9117','.0311','.0574','.0591'),
            ('.6700','.0554','.9108','.0304','.0498','.0514'),
            ('.6750','.0523','.9091','.0302','.0362','.0379'),
            ('.6801','.0487','.9072','.0306','.0200','.0216'),
            ('.6820','.0472','.9064','.0310','.0133','.0149'),
            ('.6850','.0446','.9050','.0320','.0021','.0038')]:
            t,u1,z1,g1,iw,xi=map(Q,(t,u1,z1,g1,iw,xi))
            assert u1+g1<=Q('.125') and z1+g1<=Q('.975') and K0-z1-u1-g1>t
            assert 1-(K0-u1-z1)/g1<0 and z1>=Q('.8948')
            assert 12*(1-z1)**2/(2*z1*(3-K2)**2)<Q('.035')
            assert (c1-c0)/(K1-K0)<Q('.655')/g1
            low=b-c0-tiny-deficit(K0,b,u1,z1)/g1
            print('t_min, w_max, t_max, lower bound',float(t),float(u1+g1),float(z1+g1),float(low))
            assert low > (iw if kind=='Iw' else xi)

if __name__=='__main__':
    checks()
