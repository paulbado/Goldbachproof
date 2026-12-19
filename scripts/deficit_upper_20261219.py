"""Fixed height D(20,6). All certificates use directed integer arithmetic."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

G=54000
C=10**22
K0=Q(5,3)
tau=Q(1,100000)
mu=Q(1,3)-tau


def up(a,b):
    return (a+b-1)//b


def fmt(q,upper=True):
    n=q.numerator*10**9
    i=up(n,q.denominator) if upper else n//q.denominator
    return f"{i//10**9}.{i%10**9:09d}"


# U is an upper enclosure of exp(-gamma) F.
# L is a lower enclosure of exp(-gamma) f.
# Each delay equation needs the opposite function in the same direction.
def envelopes(upper):
    n=10*G
    F=[0]*(n+1)
    f=[0]*(n+1)
    Sf=0
    SF=2*G*C
    for i in range(G,n+1):
        if i>2*G:
            Sf+=F[i-G-int(upper)]
        if i>3*G:
            SF+=f[i-G-int(not upper)]
        f[i]=up(Sf,i) if upper else Sf//i
        F[i]=up(SF,i) if upper else SF//i
    return F if upper else f


U=envelopes(True)
L=envelopes(False)
U10,L10=Q(U[10*G],C),Q(L[10*G],C)
assert U10>L10>0
print("Reference bounds",fmt(L10,False),fmt(U10))


def left_prefix(vals):
    out=[0]
    for v in vals:
        out.append(out[-1]+v)
    return out


PU,PL=left_prefix(U),left_prefix(L)


def prefix(vals,pref,s):
    x=s*G
    i=x.numerator//x.denominator
    assert G<=i<=10*G
    return (pref[i]+(x-i)*vals[i])/(G*C)


def integrated(k,y,shift,vals,pref,basic=False):
    """y integral in t of the envelope at y*d(t)-shift, t=2/3 to 1."""
    if basic:
        left=y*(3-k)/6-shift
        right=y*(Q(11,3)-k)/6-shift
        assert 1<=left<=right<=10
        return 3*(prefix(vals,pref,right)-prefix(vals,pref,left))
    left=y*(11-4*k)/18-shift
    mid=y*(12-5*k)/12-shift
    right=y*(4-k)/6-shift
    assert 1<=left<=mid<=right<=10
    a,b,c=(prefix(vals,pref,s) for s in (left,mid,right))
    return Q(18,7)*(b-a)+2*(c-b)


def errors(k,y,basic=False):
    return (integrated(k,y,0,U,PU,basic)-y*L10/3,
            y*U10/3-integrated(k,y,0,L,PL,basic))


# For the limiting H_j(x) counts, use an endpoint bound on each factor.
def masses():
    g=18000
    n=20*g
    pts=[Q(20),Q(1000,74),Q(1000,55),Q(1000,70),Q(1000,60),Q(1000,65),Q(1000,68)]
    result={}
    for above in (False,True):
        data={x:[Q(0),Q(1)] for x in pts}
        old=[0]*g+[C]*(n+1-g)
        for j in range(2,20):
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
            result[x,above]=sum(arr[2:7]),sum(arr[7:])
    return result


H=masses()
total_lo,tail_lo=H[20,False]
total_hi,tail_hi=H[20,True]
assert tail_hi<Q(".059145167")
print("H_2:6",fmt(total_lo,False),fmt(total_hi))
print("H_7:19",fmt(tail_lo,False),fmt(tail_hi))
print("Full reference",fmt(mu*total_lo,False),fmt(mu*total_hi))

# Endpoints suffice for convexity of both integrated error functions.
assert Q(8,63)-Q(25,252)-Q(13,21)**2/18>0
for k,prior in [(K0,Q(".149638686993")),(Q(2),Q(".457266529228"))]:
    delta=k-K0
    a=k-Q(5,6)+tau
    plus,minus=errors(k,Q(20))
    assert 0<plus and 0<minus
    ub=a*(1+tail_hi)+minus
    lb=a*(1+tail_lo)-plus
    margin=prior-plus-mu*tail_hi
    print("K",k,"errors +,-",fmt(plus),fmt(minus),
          "D + outside",fmt(lb,False),fmt(ub),"D + W lower",fmt(margin,False))
    assert ub<Q(".88418")+Q("1.198")*delta
    assert margin>Q(".1283")+Q(".78")*delta
    assert (Q(".1283")+Q(".78")*delta-Q(".12"))*450>Q("2.2")*k
    assert mu*total_lo-ub>Q("2.50")-Q("1.198")*delta


def absolute_error(k,b,basic=False,mesh=500):
    """Sum of absolute errors grouped by least prime, all multiplicities."""
    low=Q(1)/b
    assert b<Q(".1") and 3*b<(11-4*k)/18 and 11*b<1
    if basic:
        assert 3*b<(3-k)/6
    val=Q(0)
    i=(mesh*low).numerator//(mesh*low).denominator
    while i<20*mesh:
        y=max(Q(i,mesh),low)
        width=Q(i+1,mesh)-y
        assert width>0
        lower=integrated(k,y,1,L,PL,basic)/y
        upper=integrated(k,y,1,U,PU,basic)/y
        val+=width*max(U10/3-lower,upper-L10/3,Q(0))
        i+=1
    return val


def slice_bound(k,b,cap,basic=False):
    y=1/b
    err=absolute_error(k,b,basic)
    omitted=tail_hi-H[y,False][1]
    active=total_lo-H[y,True][0]
    bound=err+(k-Q(5,6)+tau)*omitted
    print("K <=",k,"cut",b,"all + tail",fmt(err),fmt(bound),
          "mass >=",fmt(active,False),"share >=",fmt(active/total_hi,False))
    if k==K0 and b==Q(".074"):
        assert active/total_hi>Q(".3527")
    assert bound<Q(cap)
    return bound


for k,b,cap in [(K0,".074",".1145"),(Q("1.7"),".07",".1017"),
                (Q("1.8"),".065",".1073"),(Q("1.85"),".06",".0828"),
                (Q(2),".055",".0712")]:
    slice_bound(k,Q(b),cap)

y=Q(1000,74)
gain=Q(".149638686993")-errors(K0,y)[0]-mu*H[y,True][1]
print("Residual lower at K=5/3 for cut .074",fmt(gain,False))
assert gain>Q(".0783")
print("Absolute completion alone")
slice_bound(K0,Q(".068"),".1179",basic=True)
for k in [K0,Q(2)]:
    plus,minus=errors(k,Q(20),basic=True)
    upper=(k-Q(5,6)+tau)*(1+tail_hi)+minus
    print("K",k,"global upper",fmt(upper))
    assert upper<Q(".88741")+Q("1.26")*(k-K0)
