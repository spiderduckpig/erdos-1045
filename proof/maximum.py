# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint","numpy","scipy"]
# ///
"""Certified value enclosures for the ordered diameter-two product.

Run from the proof directory with e.g.
    uv run maximum.py 8 11 126 128 --digits 40

See EVALUATION.md. The calculation uses the classification as a theorem.
A failed proposal aborts rather than giving an unverified enclosure.
"""
from pathlib import Path
import argparse,json,contextlib,io
import value_even as ve
from flint import arb,acb,arb_mat,acb_mat,ctx

if not __debug__:raise RuntimeError('Assertions required')
ctx.threads=1

def canonical(n,z):
    """Extract the free x coordinates of ROOT from the labeled sites."""
    s,_=ve.pattern(n)
    m=n//2
    U=[]
    for j in range(m):
        U.append(z[j]-z[j+m])
        U.append(z[j+1]-z[j+m] if s[j]==1 else z[j]-z[(j+m+1)%n])
    U=[v/U[0] for v in U]
    assert all((v*u.conjugate()).imag>0 for u,v in zip(U,U[1:]))
    assert U[-1].imag>0
    return [u.imag for u in (U[1:n//6] if n%6==0 else U[2:m])]

def sine_box(n):
    """SINE Sections 5–10, including the prescribed positive-definiteness check."""
    import verify_sine as vs
    ctx.prec=200
    c,cut={
        8:((1,1,2,2,2),22351),
        10:((1,1,2,1,1,2,2),22469),
        12:((1,1,2)*3,25473),
        14:((1,1,1,1,2,1,1,2,1,1,2),23588)
    }[n]
    data=json.loads(Path(f'sine{n}.json').read_text(encoding='utf8'))
    row,=[r for r in data if tuple(r['c'])==c]
    with contextlib.redirect_stdout(io.StringIO()):
        Q=vs.Bound(row,True)
        Q.check(row,arb(cut)/100000)
    G=Q.g
    u=[acb(0,t).exp()for t in Q.t]
    z=[vs.dot(v,u)for v in G.Z]
    s,_=ve.pattern(n)
    m=n//2
    E=[(j,j+m)for j in range(m)]+[(j+1,j+m)if s[j]>0 else(j,(j+m+1)%n) for j in range(m)]
    for k in range(n):
        if all(tuple(sorted(((i+k)%n,(j+k)%n))) in G.edges for i,j in E):
            return canonical(n,z[k:]+z[:k])
    raise ArithmeticError("no canonical cyclic labeling found")

def secant_box(n):
    """Return the coordinates of the SECANT winner, checking its isolation criteria."""
    import secant_root as sr
    ctx.prec=150
    d=sr.Inputs(n)
    m=n//2
    s=sr.balanced(n)
    z,lam=sr.root(d,s)
    E=sr.canon_edges(n,s)
    edges={tuple(sorted(p))for p in E}
    assert len(edges)==n and all(x>0 for x in lam)
    product=arb(1)
    for j in range(n):
        for i in range(j):
            a=abs(z[i]-z[j])
            assert a>arb('.021')
            if (i,j) in edges:assert a.contains(2)
            else:assert a<2
            product*=a*a
    assert (product/n**n).log()>d.trial
    T=[]
    for j in range(m):
        A=(z[j]-z[j+m])*d.w[j].conjugate()/2
        T.append(A.imag)
        assert A.real>arb('.02').cos()
        i,l=E[j+m]
        R=(z[i]-z[l])*d.mid[j].conjugate()/2
        for k in (j,(j+1)%m):
            B=(z[k]-z[k+m])*d.w[k].conjugate()/2
            assert (R*B.conjugate()).real>arb('.02').cos()
    energy=arb(0)
    for j in range(m):
        for i in range(j):
            k=j-i
            h=T[j]-T[i]
            energy+=h*h/2*(1/d.x.s[k]**2+1/d.x.s[m-k]**2)
    assert energy<arb('.01')
    sr.gram_check(sr.Secant(d,root=True).form(s,z,lams=lam))
    return canonical(n,z)

def linear_maps(n):
    """Z = constant + L y + M x, dx = B dt in the free coordinates t."""
    s,c=ve.pattern(n)
    m=n//2
    third=n%6==0
    k=n//6 if third else m
    B=arb_mat([[int(i==j+int(not third)) if (i or third) else -arb(c[2+j])/2
                for j in range(k-1-int(not third))] for i in range(k-1)])
    def col(j,r):
        U=[acb(0)]*n
        U[j]=r
        if third:
            h=acb(1,arb(3).sqrt())/2
            U[2*k-j]=h*r.conjugate()
            for i in range(2*k,n):U[i]=h*U[i-2*k]
        else:U[n-j]=-r.conjugate()
        C=[acb(0)]
        for i in range(m-1):
            C.append(C[-1]+s[i]*(2*U[2*i+1]-U[2*i]-U[2*i+2]))
        return [C[i]+sign*U[2*i]for sign in (1,-1)for i in range(m)]
    L=acb_mat([col(j,acb(1))for j in range(1,k)]).transpose()
    M=acb_mat([col(j,acb(0,1))for j in range(1,k)]).transpose()
    return L,M,B

def derivative(n,t,maps,hessian):
    """Gradient at a point or interval Hessian of log F in the free x coordinates."""
    z,U,_=ve.sector(n,t)
    L,M,B=maps
    D=B.nrows()
    J=acb_mat([[M[i,j]-L[i,j]*(U[j+1].imag/U[j+1].real) for j in range(D)]for i in range(n)])
    f,_=ve.forces(z)
    R=acb_mat([f])
    if not hessian:
        g=R*J
        return B.transpose()*arb_mat([[g[0,j].real]for j in range(D)])
    K=acb_mat(n,n)
    for i in range(n):
        for j in range(i):
            a=z[i]-z[j]
            u=2/(a*a)
            K[i,j]=K[j,i]=u
            K[i,i]-=u;K[j,j]-=u
    H=J.transpose()*K*J
    g=R*L
    for j in range(D):H[j,j]-=g[0,j]/(U[j+1].real**3)
    A=arb_mat([[H[i,j].real for j in range(D)]for i in range(D)])
    return B.transpose()*A*B

def small_log(n,t,truth):
    """Trap the known stationary configuration by an interval inverse-Jacobian inequality."""
    d=len(t)
    assert d==len(truth)
    r=arb('1e-19')
    assert all(abs(y-x)<r for x,y in zip(t,truth))
    maps=linear_maps(n)
    H=derivative(n,[q+arb(0,r)for q in t],maps,True)
    E=arb_mat([[H[i,j].mid() for j in range(d)]for i in range(d)]).inv()
    A=E*H
    for i in range(d):
        A[i,i]-=1
        assert sum(abs(A[i,j])for j in range(d))<arb(1)/2
    g=E*derivative(n,t,maps,False)
    error=2*max(abs(g[i,0]).upper()for i in range(d))
    assert error<r
    z,_,_=ve.sector(n,[q+arb(0,error)for q in t])
    _,P=ve.forces(z,True)
    return (P/n**n).log()

def maximum(n,digits=30):
    assert isinstance(n,int) and n>=0 and digits>=1
    box=None
    if 8<=n<128 and n%2==0:
        box=sine_box(n) if n<=14 else secant_box(n)
    ctx.prec=max(224,4*digits+120)
    unit=arb(1)/10**(digits+3)
    if n<=1:return arb(1),arb(0)
    if n==2:P=arb(4)
    elif n%2:P=n**n/(arb.pi()/(2*n)).cos()**(n*(n-1))
    elif n==4:P=4096*(7-4*arb(3).sqrt())
    elif n==6:P=2**33*(2-arb(3).sqrt())**9
    else:
        t=ve.proposal(n,3+digits//10)
        L=ve.check(n,t)[0] if n>=128 else small_log(n,t,box)
        P=(L.exp()*n**n)
    if n<=6 or n%2:L=(P/n**n).log()
    assert L.rad()<unit and P.rad()<unit*P
    return P,L

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Diameter-two ordered maximum and log(M/n^n).')
    parser.add_argument('n',type=int,nargs='+')
    parser.add_argument('--digits',type=int,default=30)
    a=parser.parse_args()
    for n in a.n:
        P,L=maximum(n,a.digits)
        print(n,'M',P.str(a.digits+3),'log(M/n^n)',L.str(a.digits+3),flush=True)
