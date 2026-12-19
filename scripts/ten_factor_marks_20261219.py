"""A factorable test for three through ten prime factors."""
if not __debug__:
    raise RuntimeError("Enable assertions")
S = 10**12
A, B, T = 300, 1000, 1000
D = 90000
assert D%(6*A)==D%(2*B)==D%(5*A)==D%(5*B)==D%(5*T)==0

def up(a,b):
    return -(-a//b)

# Lower bound on E(s)=s exp(-gamma) f(s) via E(v)=int_1^{v-1} C(t)/t dt.
# C(v)=2+int_2^{v-1} E(t)/t dt. Also verify the upper bound
# .56149 on C(9)/9 and the price 2rho(6) using the opposite rounding.
n=40000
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
    return C,E
C,E=sieve(False)
CU,EU=sieve(True)
print('ordinary and initial gap bounds',CU[-1]/(9*S),(CU[7*n]-E[7*n])/S)
assert CU[-1]*1000000 < 561465*9*S and 1000000*(CU[7*n]-E[7*n]) < 110*S
main = up(CU[-1],9)
init = CU[7*n]-E[7*n]
# R(s)=(C(s)+E(s))/2
R=[up(c+e,2) for c,e in zip(CU,EU)]

# Rough tail R_j at j>=10 through argument 67.
H=2000
m=67*H
r=[0]*H+[S]*(m-H+1)
tail=[0]*(m+1)
for j in range(2,68):
    new=[0]*(m+1)
    run=0
    for i in range(j*H+1,m+1):
        run+=up(r[i-H],i-H-1)
        new[i]=run
        if j>=10:
            tail[i]+=run
    r=new

def loss(start,split):
    # dyadic p sectors, uniform across q.
    total=0
    for i in range(start+1,T//2+1):
        v=start if i<=split else 15
        j=up((T-i+1)*H,v)
        total+=up(tail[j]*T,(i-1)*(T-i))
    return total

# Conditional costs for the lower linear sieve.
gaps={}
for v in (15,22,27):
    lst=[]
    for l in range(D//2+1):
        j=min(9*n,l*n*T//(v*D))
        lower=0 if j<=2*n else E[j]*n//j
        lst.append(up((main-lower)*T,v))
    gaps[v]=lst

# The dictionary is not needed by the proof. To recover the precise
# moving mark endpoint y=ends[k,j]/T, use this dictionary after the run.
ends={}
def prices(floor,cut):
    ts=loss(floor,cut)
    print('tail',floor,ts/S)
    vals=[]
    for k in range(5*A//3+1,2*A+1):
        if (k<=9*A//5)!=(floor==27):
            continue
        tot=0
        for j in range(B//2+1,B+1):
            w=D-j*(D//B)
            a=5*D//6-k*(D//(6*A))-j*(D//(3*B))
            d=max(w,a)
            f=6*D//6-k*(D//(6*A))-j*(D//(2*B))
            small=max(w,f-w)
            level=max(f,d)
            # w sets the second factor length. The interpolation uses
            # the smaller length lambda-u on that side instead.
            assert d*1000>=7*floor*D and level<=D//2
            inc=0
            best=10**4*S
            for i in range(floor+1,T//2):
                u=i*(D//T)
                if u<=small:
                    l=level-u
                else:
                    l=max(d-u,6*(a-u)//5)
                v=floor if i<=cut else 15
                # No smaller conditional level occurs in this u cell.
                # The final value of y lies before the first break.
                if l<=2*v*(D//T):
                    break
                inc+=up(gaps[v][l],i-1)
                if i*9>=T:
                    price=inc+R[up(T*n,i)]
                    if price<best:
                        best=price
                        ends[k,j]=i
            assert best<10**4*S and T<=9*ends[k,j] and ends[k,j]<470
            tot+=best+up(init*D,d)
        base=(2*k-2-A)*S//(2*A)
        vals.append((base-up(tot,B)-up((2*k-A)*ts,2*A),k))
    print("uniform margin and right endpoint of worst K cell",min(vals)[0]/S,min(vals)[1]/A)
    assert 1000*min(vals)[0]>22*S
prices(27,140);prices(22,95)
