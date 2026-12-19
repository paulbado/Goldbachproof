"""Disjoint composite contributions, with integer outward rounding.
Only the printed results use floating point.
"""
if not __debug__:
    raise RuntimeError("Enable assertions")

def up(a,b):
    return -(-a//b)

A,B,S = 600,2000,10**13
H = 6000
L = 120000
n = 3000
assert A%6==0 and B%2==0 and L%H==0 and L%n==0 and n%3000==0

# r[j] is an upper bound on S rho(j/H).
r = [S]*(H+1)
v = S*H
for j in range(H+1,6*H+1):
    r.append(up(v,j))
    v += r[j]-r[j-H]
g6,g7 = 2*r[5*H],2*r[6*H]
assert g6<8*S//10000 and g7<5*S//100000

# Upper R and lower R2+R3. Right/left endpoints on the
# nondecreasing function, left/right on the reciprocal.
def accumulate(upper):
    m=(10 if upper else 20)*H
    f=[0]*H+[S]*(m-H+1)
    ans=f.copy() if upper else [0]*(m+1)
    for k in range(2,11 if upper else 4):
        w=[0]*(m+1)
        v=0
        for j in range(k*H+1,m+1):
            i=j-H-1
            v+=up(f[i+1],i) if upper else f[i]//(i+1)
            ans[j]+=v
            w[j]=v
        f=w
    return ans
R = accumulate(True)
R23 = accumulate(False)

# Upper C on s=j/H through 5, as in the semiprime note.
C=[2*S]*(5*H+1)
lg=0
for j in range(3*H+1,5*H+1):
    lg += up(S,j-2*H-1)
    C[j]=C[j-1]+up(2*lg,j-H-1)

# Bounds for S log(i/L), with i<=L. Use rectangles on [i/L,1].
lo=[0]*(L+1)
hi=[0]*(L+1)
for j in range(L-1,0,-1):
    lo[j]=lo[j+1]-up(S,j)
    hi[j]=hi[j+1]-S//(j+1)

# Cap h=.349. Double-mark ordinary mass T(h) is half the
# integral log(h/(1-h-a)) da/a from 1-2h to h.
h=349*L//1000
x=11*L//100
dl=du=0
for i in range(L-2*h,h):
    dl += (lo[h]-hi[L-h-i])//(2*(i+1))
    du += up(hi[h]-lo[L-h-i-1],2*i)
print("double-mark ordinary mass",dl/S,du/S)
assert dl>49*S//10000 and du<50*S//10000

# For z=i/n and y=j/n enclose the mass of triples a<b<c
# with a>z, b<=y. The inner integral in b is decreasing in a.
# Store the suffix sums by y. All log arguments lie on the L grid.
def overlap(j):
    k=min(j,n//3)
    l=[0]*(k+1)
    u=[0]*(k+1)
    for i in range(k,n//20-1,-1):
        a=i*(L//n)
        b=min(j*(L//n),(L-a)//2)
        assert b>=a and (L-a)%2==0
        lb=lo[b]+lo[L-2*a]-hi[a]-hi[L-a-b]
        ub=hi[b]+hi[L-2*a]-lo[a]-lo[L-a-b]
        if i>n//20:l[i-1]=l[i]+max(0,lb)*n//(i*(n-i))
        if i<k:u[i]=u[i+1]+up(ub*n,i*(n-i))
    return l,u
tables={j:overlap(j) for j in range(164*n//1000,349*n//1000+1)}

def cell(k,j):
    # d = a/(6*A*B), D = b/(6*A*B), with different K rounding.
    f=6*A*B
    a=max(6*A*(B-j),(5*A-k)*B-2*A*j)
    b=max(6*A*(B-j),(6*A-2*up(k,2))*B-3*A*j)
    # y=min(.99 d,.349) and z=.01276+.242D, integer brackets.
    yl=min(99*L*a//(100*f),h)
    yu=min(up(99*L*a,100*f),h)
    zl=(319*f+6050*b)*L//(25000*f)
    zu=up((319*f+6050*b)*L,25000*f)
    assert 20*zl>L and zu<14*L//100 and 7*f*zl>a*L and zu<yl
    assert 6*a>=f and 2*a<=f
    # log(594)<6.5 by the marked-index checker; y<=.99 d.
    cm=R[up(H*L,yl)]+up((2*g7+13*g6)*f,2*a)
    def deficit_cost(zl,zu):
        s=up(H*b*L,f*zl)
        assert s<=5*H
        return up(C[s]*f,b)-R23[H*L//zu]
    cd=deficit_cost(zl,zu)
    cd2=deficit_cost(min(zl,x),min(zu,x))
    # All potentially shared rows removed from the deficit.
    # g(a)=log(h(1-a-y)/(y(1-a-h))) increases, so replace by g(x).
    # The remaining integral da/(a(1-a)) is evaluated at the endpoints.
    strip=0
    if zl<x and yl<h:
        g=hi[h]+hi[L-x-yl]-lo[yl]-lo[L-x-h]
        span=hi[x]+hi[L-zl]-lo[zl]-lo[L-x]
        strip=up(g*span,S)
    # Original z, capped y, common reference mass.
    ol=tables[yl*n//L][0][up(zu*n,L)]
    ou=tables[up(yu*n,L)][1][zl*n//L]
    return cm,cd,cd2+strip,ol,ou,strip,up(C[up(H*b*L,f*zl)]*f,b)

rows=[]
for k in range(5*A//3+1,2*A+1):
    cm,cd,cs,ol,ou,strip,actual=map(sum,zip(*(cell(k,j) for j in range(B//2+1,B+1))))
    base=(2*k-2-A)*S//(2*A)
    # On (.5,.647], .99*(1-t_+)>=.349, so the whole
    # balanced triple class gets charged twice.
    assert 99*353>=349*100
    loss=up(du*(1000*k-647*A),1000*A)
    marked=base-up(cm,B)-loss
    full=base-up(cd,B)+marked
    disjoint=base-up(cs,B)+marked
    rows.append((marked,full,disjoint,ol//B,up(ou,B),up(strip,B),up(actual,B)-base))
for i,name in enumerate(("marked","pair-disjoint","row-disjoint","overlap lower","overlap upper","strip upper","actual upper less W")):
    vals=[r[i] for r in rows]
    print(name,min(vals)/S,max(vals)/S)

for m,f,d,l,u,s,a in rows:
    assert min(1000*m-191*S,1000*f-220*S,1000*d-171*S)>0
    assert 1000*l>477*S and 1000*u<514*S and 1000*s<114*S
    assert 1000*a<2231*S
