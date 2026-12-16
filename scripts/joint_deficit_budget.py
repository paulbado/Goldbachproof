import math, random
def primerange(a,b):
    s=bytearray([1])*b; s[0]=s[1]=0
    for i in range(2,int(b**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(a,b) if s[i]]
P=10007; rows=list(primerange(3,P+1))
random.seed(1)
for trial in range(3):
    N=2*random.randrange(int(P**(5/3))//2, int(2*P**(5/3))//2)
    M=[N-l for l in rows]
    used=0.0; budget=0.0
    for i in range(len(rows)):
        for j in range(i+1,len(rows)):
            g=math.gcd(M[i],rows[j]-rows[i])
            if g>1: used+=math.log(g)
            budget+=math.log(rows[j]-rows[i])
    # per-row shared mass: sum over other rows of log gcd vs log(N-l)
    fr=[]
    for i in range(0,len(rows),50):
        s=sum(math.log(math.gcd(M[i],rows[j]-rows[i])) for j in range(len(rows)) if j!=i)
        fr.append(s/math.log(M[i]))
    print(f"N={N} pairs: used/budget={used/budget:.4f}  per-row shared mass/log(N-l): mean={sum(fr)/len(fr):.3f} min={min(fr):.3f}")
