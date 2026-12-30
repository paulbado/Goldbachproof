"""Claude Code audit companion, 2026-12-30: independent float checks of #121 notes 539a996, ed1bb88, a655750, 969ce7f
and the joint LP showing the new caps do not bind under (total count <= 1) + switched envelope. Run: python3 -I <file>"""
# ---- Part 1: independent adaptive quadrature of all caps and gains ----
import numpy as np
from scipy import integrate
c=5/24; s0,s1=1.295,1.414
def par(K): return K-s1, K-s0
def H(K,t):
    a,b=par(K); x=max(a,t)
    return 0 if x>=b else 2*(b-x)+2*(K-.5)*np.log((.5-x)/(.5-b))
def F(K,t,B=None):
    a,b=par(K); B=b if B is None else B
    al=B-t; be=(.5-t)/2
    if al<=0: return 0
    return 1 if al>=be else 1/(1+np.log(be/al))
def bath(K,x,u): return (K-.5)*u+2*(.5-x)*(1-np.exp(-u/2))
def D(K,t):
    a,b=par(K); x=max(a,t)
    if x>=b: return 0
    A=2*np.log((.5-x)/(.5-b)); u=min(A,F(K,t)); return min(K-.5,bath(K,x,u))
q=lambda f,lo,hi: integrate.quad(f,lo,hi,limit=400,epsabs=1e-11)[0]
for K in (5/3,1.68):
    a,b=par(K)
    M0=q(lambda t:H(K,t)/t,c,b); C1=q(lambda t:min(K-.5,H(K,t))/t,c,b); D2=q(lambda t:D(K,t)/t,c,b)
    S0=q(lambda w:2*(K-w)/(.5-w)*(1-np.log(w/c)),a,b); tot=q(lambda w:2*(K-w)/(.5-w),a,b)
    logonly=(K-.5)*np.log(b/c)
    print(f"K={K:.5f} a={a:.5f} b={b:.5f} M0={M0:.6f} note1={C1:.6f} logonly={logonly:.6f} note2={D2:.6f} S0={S0:.6f} M0+S0={M0+S0:.6f} total={tot:.6f}")
    # dominant k=2 gain and nondominant gain
    def gains(K,n=700):
        a,b=par(K); g2=0; gnd=0
        t1s=np.linspace(0.02,c,n+1); h1=t1s[1]-t1s[0]
        for t1 in (t1s[:-1]+h1/2):
            t2s=np.linspace(0.02,t1,n+1); h2=t2s[1]-t2s[0]
            for t2 in (t2s[:-1]+h2/2):
                t=t1+t2
                if t<=c or t>=b: continue
                x=max(a,t); B0=min(b,t+t2); B=min(b,t+2*t2)
                wgt=h1*h2/(t1*t2)
                def HD(Bx,alB):
                    if x>=Bx: return 0,0
                    A=2*np.log((.5-x)/(.5-Bx)); Hh=(K-.5)*A+2*(Bx-x)
                    u=min(A,F(K,t,alB)); return Hh,min(K-.5,bath(K,x,u))
                H0,D0=HD(B0,B0)
                g2+=max(0,H0-D0)*wgt
                if x<B:
                    lo=max(x,B0)
                    H1=q(lambda w:2*(K-w)/(.5-w)*(1-np.log((w-t)/t2)),lo,B) if B>lo else 0
                    A=2*np.log((.5-x)/(.5-B)); u=min(A,F(K,t,B0)); DB=min(K-.5,bath(K,x,u))
                    gnd+=max(0,H0-D0,H0+H1-DB)*wgt
        return g2,gnd
    g2,gnd=gains(K,250)
    print(f"   G2={g2:.5f} Gnd={gnd:.5f} smooth_dom={S0-g2:.5f} smooth_nd={S0-gnd:.5f}  crude total marked+smooth={D2+S0-gnd:.5f}  vs 7/6={7/6:.5f}")

# ---- Part 2: scalar-class LP ----
from scipy.optimize import linprog

from scipy.optimize import linprog

c=5/24; s0,s1=1.295,1.414
def F(K,t):
    b=K-s0; al=b-t; be=(.5-t)/2
    if al<=0: return 0
    return 1 if al>=be else 1/(1+np.log(be/al))
for K,Wm,Ws in ((5/3,.549939138088,.874932724835),(1.68,.613550275359,.847042088504)):
    a,b=K-s1,K-s0
    # marked count cap from note 2: int u_K dt/t
    def u(t):
        x=max(a,t); A=2*np.log((.5-x)/(.5-b)); return min(A,F(K,t))
    Cm=integrate.quad(lambda t:u(t)/t,c,b,limit=300)[0]
    n=2000; w=np.linspace(a,b,n+1); wm=(w[:-1]+w[1:])/2; h=w[1]-w[0]
    env=2/(.5-wm)*h; capm=env*np.log(wm/c); caps=env*(1-np.log(wm/c))
    sw=K-wm
    # vars: x_m (n), x_s (n)
    cobj=-np.concatenate([sw,sw])
    A=[np.concatenate([np.ones(n),np.ones(n)]), np.concatenate([np.ones(n),np.zeros(n)]),
       np.concatenate([sw,np.zeros(n)]), np.concatenate([np.zeros(n),sw])]
    bub=[1,Cm,Wm,Ws]
    r=linprog(cobj,A_ub=A,b_ub=bub,bounds=[(0,x) for x in np.concatenate([capm,caps])])
    r0=linprog(cobj,A_ub=A[:1],b_ub=[1],bounds=[(0,x) for x in np.concatenate([capm,caps])])
    print(f"K={K:.4f} marked count cap={Cm:.4f}  LP with new caps={-r.fun:.5f}  LP old envelope only={-r0.fun:.5f}  7/6={7/6:.5f}")

# ---- Part 3: t-resolved marked LP ----
from scipy.sparse import lil_matrix
for K,Ws in ((5/3,.874932724835),(1.68,.847042088504)):
    a,b=K-s1,K-s0
    nw,nt=240,120
    w=np.linspace(a,b,nw+1); wm=(w[:-1]+w[1:])/2; hw=w[1]-w[0]
    t=np.linspace(c,b,nt+1); tm=(t[:-1]+t[1:])/2; ht=t[1]-t[0]
    env=2/(.5-wm)*hw
    idx={}; caps=[]; obj=[]
    for i,tt in enumerate(tm):
        for j,ww in enumerate(wm):
            if ww>=max(a,tt):
                idx[(i,j)]=len(caps); caps.append(env[j]*ht/tt); obj.append(K-ww)
    nm=len(caps)
    for j,ww in enumerate(wm):
        caps.append(env[j]*(1-np.log(ww/c))); obj.append(K-ww)
    nv=len(caps); A=lil_matrix((2+2*nt,nv)); bu=[1,Ws]
    A[0,:]=np.ones(nv)
    for j in range(nw): A[1,nm+j]=K-wm[j]
    r=2
    for i,tt in enumerate(tm):
        for (ii,j),k in idx.items():
            if ii==i: A[r,k]=1; A[r+1,k]=K-wm[j]
        bu+= [F(K,tt)*ht/tt,(K-.5)*ht/tt]; r+=2
    res=linprog(-np.array(obj),A_ub=A.tocsr(),b_ub=bu,bounds=[(0,x) for x in caps],method='highs')
    x=res.x; cm=x[:nm].sum(); cs=x[nm:].sum()
    print(f"K={K:.4f} t-resolved marked + smooth scalar: max weighted={-res.fun:.5f} (marked count {cm:.4f}, smooth count {cs:.4f}, smooth weighted {(x[nm:]*np.array(obj[nm:])).sum():.4f})")

# ---- Addendum 1 (#158 ChatGPT cross-review 8210045391): float re-check of the labelled lift, sharp G, relabelling LP ----
def addendum1():
    import numpy as np
    from scipy import integrate
    K=5/3;c=5/24;a=K-1.414;b=K-1.295;x=.28;d=.35
    A=lambda w:8 if w<=x else 6.8
    w=np.linspace(a,b,200001)
    Aw=np.array([A(v) for v in w]); m=Aw*np.log(np.minimum(w,d)/c); R=8-m
    print("marked env slack",(2/(.5-w)-Aw).min(),"smooth env slack",(2*(1-np.log(w/c))/(.5-w)-R).min(), "R>=0",R.min())
    def F(t):
        al=b-t;be=(.5-t)/2
        return 0 if al<=0 else (1 if al>=be else 1/(1+np.log(be/al)))
    C=lambda t:8*max(0,x-max(a,t))+6.8*max(0,b-max(x,t))
    ts=np.linspace(c,d,20001); print("min F-C on [c,d]",min(F(t)-C(t) for t in ts))
    Wt=lambda t:integrate.quad(lambda v:A(v)*(K-v),max(a,t),b,points=[x])[0]
    print("max weighted marginal",max(Wt(t) for t in np.linspace(c,d,200)),"K-.5",K-.5)
    q=lambda f:integrate.quad(f,a,b,points=[x,d],limit=200)[0]
    mc=q(lambda v:A(v)*np.log(min(v,d)/c)); mw=q(lambda v:(K-v)*A(v)*np.log(min(v,d)/c)); sw=q(lambda v:(K-v)*(8-A(v)*np.log(min(v,d)/c)))
    print("marked count",mc,"marked weighted",mw,"smooth weighted",sw,"total weighted",mw+sw, "count",8*(b-a))
    # note-2 per-t bathtub D_K(t) vs actual marked weighted per t
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix
    K=5/3;c=5/24;a=K-1.414;b=K-1.295
    def F(t):
        al=b-t;be=(.5-t)/2
        return 0 if al<=0 else (1 if al>=be else 1/(1+np.log(be/al)))
    def run(f,nw=240,nt=160):
        w=np.linspace(a,b,nw+1); wm=(w[:-1]+w[1:])/2; hw=w[1]-w[0]
        t=np.linspace(c,b,nt+1); tl,th=t[:-1],t[1:]; tm=(tl+th)/2
        vars=[];caps=[]
        for i in range(nt):
            for j in range(nw):
                if wm[j]>tl[i]:
                    # generous: harmonic mass of t-cell intersect t<=w
                    hi=min(th[i],wm[j]); vars.append((i,j)); caps.append(2/(.5-wm[j])*hw*np.log(hi/tl[i]))
        nm=len(vars)
        for j in range(nw): caps.append(2*(1-np.log(wm[j]/c))/(.5-wm[j])*hw)
        nv=len(caps)
        obj=np.zeros(nv); obj[nm:]=K-wm
        Aeq=lil_matrix((nw,nv)); beq=np.full(nw,f*hw)
        for k,(i,j) in enumerate(vars): Aeq[j,k]=1
        for j in range(nw): Aeq[j,nm+j]=1
        Aub=lil_matrix((2*nt,nv)); bub=[]
        for k,(i,j) in enumerate(vars): Aub[2*i,k]=1; Aub[2*i+1,k]=K-wm[j]
        for i in range(nt):
            # generous per-t caps: use F at left end (F nonincreasing) and ln(th/tl)
            r=np.log(th[i]/tl[i]); bub+=[F(tl[i])*r,(K-.5)*r]
        res=linprog(obj,A_ub=Aub.tocsr(),b_ub=bub,A_eq=Aeq.tocsr(),b_eq=beq,bounds=[(0,x) for x in caps],method='highs')
        return res.status, (res.fun if res.status==0 else None)
    for f in (.875/.119, .875/.119+.6):
        print(f"field density {f:.4f}: weighted {f*(b-a)*(K-(a+b)/2):.5f}; min smooth weighted (LP, generous caps) =",run(f))
    print("aggregate smooth cap S0-G_true =",1.032746-0.19472, " certified #969ce7f cap .874933")
    # G_true(5/3) by midpoint quadrature of the 969ce7f max-formula (n=150,300,500): .194754, .194707, .194720
addendum1()
