"""Directed bounds, fixed N. Run with python3 scripts/residual_band_20261220.py."""
from contextlib import redirect_stdout
from io import StringIO

# This also runs the assertions from the previous certificate.
with redirect_stdout(StringIO()):
    from deficit_upper_20261219 import (
        Q, C, K0, tau, mu, U, L, PU, PL, U10, L10,
        integrated, prefix, H, fmt, up, errors
    )

Y = Q(500,37)
V0, V2 = Q(".149638686993"), Q(".457266529228")
cuts = [Q(1,3), Q(5,13), Q(25,52), Q(1,2), Q(27,52), Q(3,5)]
gains = [(2,-3,66), (20,-39,390), (8,-15,246), (-7,15,246), (-19,39,390)]


def level(k,t,line):
    a,b,c = line
    return (6-k-3*t)/6+(a*k+b*t)/c


for j,(a,b,c) in enumerate(gains):
    assert Q(a,c)<Q(1,6) and Q(b,c)<Q(1,2)
    if j:
        x = cuts[j]
        assert level(Q(1),x,gains[j-1]) == level(Q(1),x,gains[j])


def plus(k,y):
    value = -y*L10/3
    for left,right,line in zip(cuts,cuts[1:],gains):
        t1,t2 = max(Q(2,3),k*left), min(Q(1),k*right)
        if t1>=t2:
            continue
        a,b,c = line
        s1,s2 = y*level(k,t1,line), y*level(k,t2,line)
        assert 1 <= s2 < s1 <= 10
        value += (prefix(U,PU,s1)-prefix(U,PU,s2))/(Q(1,2)-Q(b,c))
    return value


def prior(k):
    return V0+3*(k-K0)*(V2-V0)


def band(y,grid=3000):
    # affine lower support on left, upper integral at right
    return min((prior(Q(j-1,grid))-plus(Q(j,grid),y),j)
               for j in range(5*grid//3+1,2*grid+1))


def counts(pts):
    g=18000
    n=14*g
    result={}
    for above in (False,True):
        data={x:[Q(0),Q(1)] for x in pts}
        old=[0]*g+[C]*(n+1-g)
        for j in range(2,14):
            new=[0]*(n+1)
            for i in range(j*g+1,n+1):
                r=i-g
                inc=up(old[r],r-1) if above else old[r-1]//r
                new[i]=new[i-1]+inc
            old=new
            for x in pts:
                t=g*x
                r=up(t.numerator,t.denominator) if above else t.numerator//t.denominator
                data[x].append(Q(old[r],C))
        for x,arr in data.items():
            result[x,above]=arr
    return result


def absolute(k,b,mesh=1000):
    assert 11*b<1 and 2*b<(11-4*k)/18
    val=Q(0)
    y=1/b
    while y<Y:
        step=min(Q(1,mesh), Y-y)
        lower=integrated(k,y,1,L,PL)/y
        upper=integrated(k,y,1,U,PU)/y
        val+=step*max(U10/3-lower, upper-L10/3, Q(0))
        y+=step
    return val


cases = [(K0,81,7058,1041), (Q("1.70"),80,6991,914), (Q("1.80"),78,6854,650),
         (Q("1.90"),77,6632,513), (Q(2),76,6112,373)]
bs = [Q(i,1000) for _,i,_,_ in cases]
data = counts([Y]+[1/b for b in bs])
lo,hi = data[Y,False],data[Y,True]
assert (sum(hi[2:7]),sum(hi[7:])) == H[Y,True]
print("E+ at endpoints",fmt(plus(K0,Y)),fmt(plus(Q(2),Y)))
print("E- at 5/3 with older level",fmt(errors(K0,Y)[1]))
m,cell = band(Y)
print("worst right grid index",cell)
for j,threshold in [(5,6335),(6,8146)]:
    tail=sum(hi[j+1:])
    value=m-mu*tail
    print("through",j,"tail",fmt(tail),"lower",fmt(value,False))
    assert value > Q(threshold,100000)
assert V0-plus(K0,Y)-mu*sum(hi[7:]) > Q(".08160")

for k,i,cap,share_floor in cases:
    b=Q(i,1000)
    other=data[1/b,True]
    diff=sum(hi[7:])-sum(data[1/b,False][7:])
    cost=absolute(k,b)+(k-Q(5,6)+tau)*diff
    removed=cost+mu*other[6]
    share=1-sum(other[2:6])/sum(lo[2:7])
    print("K <=",k,"b",b,"slice",fmt(cost),"6th",fmt(mu*other[6]),
          "sum",fmt(removed),"share",fmt(share,False))
    assert cost < Q({81:5954, 80:5805, 78:5486, 77:5164, 76:4537}[i],100000)
    assert removed<Q(cap,100000) and share>Q(share_floor,10000)
    direct,j=band(1/b)
    direct-=mu*sum(other[6:])
    print("uniform lower for retained deficit plus W",fmt(direct,False))
    assert direct>Q(".01339")

# W <= K A_1/M+o(1) and A_2/M <= log 9+o(1) < 2.2.
assert Q(".08146")-Q(".0783")==Q(".00316")
assert Q(".00316")*1400>2*Q("2.2")


# Additional fixed-modulus rectangle, reusing Q, fmt, counts, Y, hi and data.
def logpair(a):
    """Enclose log(a) for positive rational a by the atanh series."""
    if a < 1:
        low, high = logpair(1/a)
        return -high, -low
    z = (a-1)/(a+1)
    h = 80
    lo = sum(2*z**i/i for i in range(1, 2*h, 2))
    return lo, lo+2*z**(2*h+1)/((2*h+1)*(1-z*z))


def rectangle():
    mass = sum(hi[2:7])-sum(data[Q("12.5"), False][2:7])
    assert mass < Q(".566876359")
    total = sum(counts([Q("11.5")])[Q("11.5"), False][1:6])
    assert total > Q("6.43405977") > Q("6.94")*Q(".926")
    x = 2/Q("13.88")
    delta = 2*logpair(x/Q(".12"))[1]-Q("13.88")*(x-Q(".12"))
    lo, upper = logpair(Q(80,74))
    assert delta > 0
    bound = Q(".566876359")*(Q(".80")-Q(2,3))+upper*delta
    print("Individual p,q upper",fmt(bound))
    assert bound < Q(".078042")
    z,r = Q(".08"),Q(".926")
    for D,v,c in [(Q(".24"),Q(".21"),Q("1.9726")),
                  (Q(".22"),Q(".204"),Q(".3205"))]:
        assert 2*z<D<4*z and r/6<v<D
        integral = logpair(v/z)[1]+(D/v-1)*logpair((D-v)/(D-z))[1]
        coef = 2/D*(logpair(D/z-1)[0]-integral/(6-r/v))
        print("Individual p,q incidence",fmt(coef,False))
        assert coef>c
    assert 2/Q(".22")+Q("1.97") < Q("13.88")
    bound -= lo*(Q("1.97")*(Q(".68")-Q(2,3))+Q(".32")*Q(".02"))
    print("Individual p,q improved",fmt(bound))
    assert bound < Q(".075495")


rectangle()
