"""Outward integer bounds for the two single-deficit marginal models."""
if not __debug__:
    raise RuntimeError("Enable assertions")

S = 10**12
N = 2400  # quadrature in s
A = 240   # t cells
H = 600   # roughness grid
X = 14
assert N % A == 0 and A % 6 == 0

def up(a, b):
    return -(-a // b)

def logs(a, b):
    # S*log(a/b), 1<=a/b<=2, via 2 atanh((a-b)/(a+b)).
    assert b <= a <= 2*b
    p,q = a-b,a+b
    lo = sum(2*S*p**j // (j*q**j) for j in range(1,32,2))
    assert 2*S*9 < 8*3**33
    return lo, lo+17

half = N//2
K = 5*N//3
b = K-N
L = 3*half
def ratios(i):
    # numerator and denominator logs in the pair density
    if i <= L:
        return logs(2*(i-b),N), logs(2*i-N,N)
    return logs(i-b,i-N), logs(N,i-N)

pair = {}
for i in range(K-half,K):
    (p1,p2),(q1,q2) = ratios(i)
    (r1,r2),(s1,s2) = ratios(i+1)
    # In each cell each logarithm is monotone.
    pair[i] = (3*i*S*min(p1,r1)//(N*max(q2,s2)),
               up(3*(i+1)*S*max(p2,r2),N*min(q1,s1)))

def bounds(t,u):
    # bound m on t/N < T < u/N
    lo = hi = 0
    if t>=b:
        lo += 3*t*(S-logs(2*(K-t),N)[1])//N
        hi += up(3*u*(S-logs(2*(K-u),N)[0]),N)
    else:
        assert u<=b
    for i in range(max(K-half,u+half),min(K,t+N)):
        lo += pair[i][0]//(i+1-t)
    for i in range(max(K-half,t+half),min(K,u+N)):
        hi += up(pair[i][1],i-u)
    return lo,hi

# Bounds on R_j(v/H), accumulated by rectangles.
M=X*H
ones=[0]*H+[S]*(M-H+1)
low=[None,ones]
high=[None,ones]
for j in range(2,X+1):
    p=[0]*(M+1)
    q=[0]*(M+1)
    for v in range(j*H+1,M+1):
        i=v-H-1
        p[v]=p[v-1]+low[j-1][i]//(i+1)
        q[v]=q[v-1]+up(high[j-1][i+1],i)
    low.append(p)
    high.append(q)
totlo=[sum(values) for values in zip(*low[1:])]
tothi=[sum(values) for values in zip(*high[1:])]
odd=[max(S,sum(values)) for values in zip(*low[1::2])]
even=[sum(values) for values in zip(*high[2::2])]

least = [100*S]*4
small,large = 10*S,0
for k in range(A//2,A):
    t,u=k*N//A,(k+1)*N//A
    a,c=bounds(t,u)
    small=min(small,a)
    large=max(large,c)
    # d(t) = max(1-t, (13-9t)/18, (34-21t)/54)
    D = max(54*(A-k),3*(13*A-9*k),34*A-21*k)
    E = 54*A
    assert 0<D and 2*D<=E
    for j in [2,3]:
        assert low[j][M] > max(c-S,S)
        for v in range(H,M):
            p=low[j][v]
            if c>S and p<c-S:
                # excess above ordinary. The upper envelope uses odd R_h.
                lhs=tothi[v+1]-high[j][v+1]+c-S
                rhs=2*E*odd[v*D//E]//D
                least[j-2] = min(least[j-2],rhs-lhs)
            if a<S and p<S:
                lhs=totlo[v]-up((S-a)*(S-p),S)
                rhs=up(2*E*even[up((v+1)*D,E)],D)
                least[j] = min(least[j],lhs-rhs)

print('m envelope',small/S,large/S)
print('upper and lower active margins, j=2,3',*(v/S for v in least))
print('R_2 and R_3 at 14',low[2][M]/S,low[3][M]/S)
print('R total at 12,14',totlo[12*H]/S,tothi[M]/S)
assert small*100 > 79*S and large*100 < 332*S
assert min(least)*5 > S
assert totlo[12*H]*10 > 67*S and tothi[M] < 8*S
assert logs(5,3)[1]*7 < 4*S
assert logs(1226,1000)[0]*5 > S
assert low[2][M]*2 > 5*S and low[3][M]*2 > 5*S
