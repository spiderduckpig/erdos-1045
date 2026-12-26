# /// script
# requires-python = ">=3.13"
# dependencies = ["numpy","scipy","python-flint"]
# ///
"""Evaluate the even answer by ROOT and EVALUATION (4).

Usage: uv run value_even.py 128 130 132
For 6 <= n < 128 outputs a numerical cross-check only.
The floating-point step proposes sine coordinates. All enclosures for n>=128
are recomputed using just the dyadic trial coordinates and interval arithmetic.
"""
import os,sys
for key in ('OMP','OPENBLAS','MKL','NUMEXPR','BLIS'):
    os.environ[key+'_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import solve
from flint import arb,acb,arb_mat,ctx

def pattern(n):
    assert n>=6 and n%2==0
    m=n//2
    b=(m+1)//3
    s=[1]*b+[-1]*(m-2*b)+[1]*b
    c=[]
    for j,a in enumerate(s):
        c.extend((-(s[j-1]+a) if j else s[-1]-a,2*a))
    assert c[0]==0 and c[1]==2
    return s,c

def float_trial(n):
    """Untrusted Newton proposal on the sector in ROOT. Returns x values and inverse."""
    s,c=pattern(n)
    m=n//2
    U=np.eye(n)
    d=U[::2]
    Q=np.array(s)[:,None]*(2*U[1::2]-d-np.vstack((d[1:],-d[:1])))
    assert (Q.sum(axis=0)==c).all()
    C=np.vstack((np.zeros((1,n)),np.cumsum(Q[:-1],axis=0)))
    A=np.vstack((C+d,C-d))
    third=n%6==0
    if third:
        k=n//6
        h=np.exp(np.pi*1j/3)
        A=A[:,:2*k]+h*A[:,2*k:4*k]+h*h*A[:,4*k:]
        base=A[:,0]+np.exp(np.pi*1j/6)*A[:,k]
        B=np.eye(k-1)
    else:
        k=m
        h=-1
        base=A[:,0]+1j*A[:,k]
        B=np.vstack((-np.array(c[2:m])/2,np.eye(m-2)))
    L=A[:,1:k]+h*A[:,-1:k:-1]
    M=1j*(A[:,1:k]-h*A[:,-1:k:-1])
    x=np.sin(np.pi*np.arange(1,k)/n)
    if not third:x[0]=(-c[m]/2-np.array(c[2:m])@x[1:])/2
    if k==1:return x,None
    for step in range(10):
        assert np.all(np.diff(np.r_[0.,x,.5 if third else 1.])>0)
        y=np.sqrt(1-x*x)
        z=base+L@y+M@x
        J=M-L*(x/y)
        D=z[:,None]-z[None,:]
        np.fill_diagonal(D,1)
        D=1/D
        np.fill_diagonal(D,0)
        F=2*D.sum(axis=1)
        g=B.T@(F@J).real
        H=2*D*D
        np.fill_diagonal(H,-H.sum(axis=1))
        H=B.T@(J.T@H@J-np.diag((F@L)/y**3)).real@B
        dx=solve(H,g,assume_a='sym')
        x-=B@dx
        if max(abs(dx))<1.e-13:break
    return x,solve(H,np.eye(len(H)),assume_a='sym')

def sector(n,t):
    """Exact x_1 from closure if required. t contains every other dyadic x."""
    s,c=pattern(n)
    m=n//2
    x=list(t)
    third=n%6==0
    k=n//6 if third else m
    if not third:
        x.insert(0,(-arb(c[m])/2-sum(c[j]*x[j-2] for j in range(2,m)))/2)
    assert len(x)==k-1
    v=arb(0)
    for a in x:
        assert a>v
        v=a
    assert v<(arb(1)/2 if third else 1)
    u=[acb((1-t*t).sqrt(),t) for t in x]
    if third:
        h=acb(1,arb(3).sqrt())/2
        a=[acb(1)]+u+[acb(arb(3).sqrt(),1)/2]+[h*q.conjugate()for q in reversed(u)]
        U=a+[h*q for q in a]+[h*h*q for q in a]
    else:
        U=[acb(1)]+u+[acb(0,1)]+[-q.conjugate()for q in reversed(u)]
    U.append(acb(-1))
    C=[acb(0)]
    for j in range(m):
        C.append(C[-1]+s[j]*(2*U[2*j+1]-U[2*j]-U[2*j+2]))
    assert C[-1].contains(0)
    z=[C[j]+sign*U[2*j]for sign in (1,-1)for j in range(m)]
    return z,U,C

def forces(z,product=False):
    """Wirtinger coefficients in the convention d log F = Re sum f_i dz_i."""
    n=len(z)
    f=[acb(0)]*n
    P=arb(1)
    for j in range(n):
        for i in range(j):
            a=z[j]-z[i]
            g=2/a
            f[j]+=g
            f[i]-=g
            if product:P*=a.real*a.real+a.imag*a.imag
    return f,P

def improve(n,t,B):
    """One step with the same untrusted approximate inverse. Reverse the center recurrence."""
    s,c=pattern(n)
    m=n//2
    z,U,_=sector(n,t)
    f,_=forces(z)
    T=[acb(0)]*n
    h=acb(0)
    for j in reversed(range(m)):
        T[2*j]+=f[j]-f[j+m]-s[j]*h
        T[2*j+1]=2*s[j]*h
        if j+1<m:T[2*j+2]-=s[j]*h
        h+=f[j]+f[j+m]
    third=n%6==0
    if third:
        k=n//6
        a=acb(1,arb(3).sqrt())/2
        T=[T[j]+a*T[2*k+j]+a*a*T[4*k+j]for j in range(2*k)]
    else:
        k=m
        a=-1
    g=[]
    for j in range(1,k):
        y=U[j].real
        x=U[j].imag
        g.append(((acb(-x/y,1)*T[j])+a*acb(-x/y,-1)*T[-j]).real)
    if not third:g=[g[j-1]-c[j]*g[0]/2 for j in range(2,m)]
    step=B*arb_mat(len(t),1,g)
    return [(v-step[i,0]).mid()for i,v in enumerate(t)]

def proposal(n,steps=4):
    x,B=float_trial(n)
    if n==6:return []
    t=[arb(float(a))for a in (x if n%6==0 else x[1:])]
    inverse=arb_mat(B.tolist())
    for _ in range(steps):t=improve(n,t,inverse)
    return t

def window(n,U,C):
    """Tests (1) in EVALUATION. x order and closure were enforced in sector()."""
    m=n//2
    w=[]
    for j in range(2*n):
        h=arb.pi()*j/n
        w.append(acb(h.cos(),h.sin()))
    r=[];p=[]
    for j in range(m):
        a=U[2*j]*w[2*j].conjugate()
        h=U[2*j+1]*w[2*j+1].conjugate()
        assert a.real>arb('.99') and h.real>0
        r.append(a.imag)
        b=n*(C[j+1]-C[j])/(w[2*j+2]-w[2*j])
        assert abs(b.imag)<arb('1.8')
        p.append(b.real)
    # Real r has period m, real p is antiperiodic. Use the n-point mean.
    S2=arb(0)
    for l in range(2,n,2):
        q=sum(r[j]*w[(2*j*l)%(2*n)] for j in range(m))/m
        S2+=n*l*(n-l)*(q.real*q.real+q.imag*q.imag)/2
    W2=arb(0)
    for l in range(3,n-2,2):
        q=sum(p[j]*w[(2*j*l)%(2*n)] for j in range(m))/m
        gamma=(l-1)*(n-l-1)*w[1].imag*w[1].imag/(n*w[l-1].imag*w[l+1].imag)
        W2+=gamma*(q.real*q.real+q.imag*q.imag)/2
    assert n*n*S2<arb('56.25') and n*n*W2<25
    return n*S2.sqrt(),n*W2.sqrt()

def dot(x,y):return (x*y.conjugate()).real
def area(x,y):return (x.conjugate()*y).imag

def residual(z,f):
    """Propose contact weights by eliminating leaves, then check the full forces directly."""
    n=len(z)
    m=n//2
    s,_=pattern(n)
    adj=[set()for j in range(n)]
    E=[(j,j+m)for j in range(m)]+[(j+1,j+m)if s[j]>0 else(j,(j+m+1)%n)for j in range(m)]
    for i,j in E:
        adj[i].add(j);adj[j].add(i)
    F=[v.conjugate()for v in f]
    g=F.copy()
    lam={}
    for i,A in enumerate(adj):
        if len(A)!=1:continue
        j=next(iter(A))
        d=(z[i]-z[j])/2
        b=dot(F[i],d).mid()
        lam[min(i,j),max(i,j)]=b
        g[j]+=b*d
    for i,A in enumerate(adj):
        if len(A)==1:continue
        j,k=sorted(v for v in A if len(adj[v])>1)
        D=(z[i]-z[j])/2
        H=(z[i]-z[k])/2
        if j>i:lam[i,j]=(area(g[i],H)/area(D,H)).mid()
        if k>i:lam[i,k]=(area(D,g[i])/area(D,H)).mid()
    for i,j in E:
        t=lam[min(i,j),max(i,j)]*(z[i]-z[j])/2
        F[i]-=t
        F[j]+=t
    return sum(abs(t)*abs(t)for t in F)

def evaluate(n,steps=4):
    t=proposal(n,steps)
    return check(n,t)

def check(n,t):
    """For n>=128, only this call and its subroutines are needed to certify the result."""
    assert all(q.is_exact()for q in t)
    z,U,C=sector(n,t)
    f,P=forces(z,True)
    L=P.log()-n*arb(n).log()
    e=residual(z,f)*11/(n-1)
    if n<128:return L,e,None
    norms=window(n,U,C)
    assert e.is_finite()
    return L+arb(0,e.upper()),e,norms

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ctx.prec=224
    for key in sys.argv[1:] or ('128','130','132'):
        n=int(key)
        L,E,window_norms=evaluate(n)
        print('certified' if n>=128 else 'numerical',n,L,flush=True)
        print(' force bound',E.str(6),'window norms times n',None if window_norms is None else [v.str(7) for v in window_norms],flush=True)
