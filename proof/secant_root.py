# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint","numpy","scipy"]
# ///
"""Balanced equality roots and the global secant at each root."""
from secant_matrix import *
from scipy.linalg import solve,inv
from flint import arb_mat
import warnings
def kkt(d,edges,y,mode=1,build=True):
    # Lagrangian mu - sum Lambda*(|zij|^2/4-1) - linear gauges
    n=d.n;L=3*n+3
    z=O if mode else 0.
    g=[z]*L
    if build:H=[[z]*L for _ in range(L)]
    for i in range(n):
        h=2*i
        for j in range(i):
            k=2*j
            x=y[h]-y[k];w=y[h+1]-y[k+1]
            u=2/(x*x+w*w)
            r=x*u;t=w*u
            g[h]+=r;g[k]-=r;g[h+1]+=t;g[k+1]-=t
            if build:pair(H,i,j,u-r*r,-r*t,u-t*t)
    for k,(i,j) in enumerate(edges,2*n):
        x=(y[2*i]-y[2*j])/2
        v=(y[2*i+1]-y[2*j+1])/2
        g[k]=1-x*x-v*v
        for h,r in [(2*i,-x),(2*i+1,-v),(2*j,x),(2*j+1,v)]:
            g[h]+=y[k]*r
            if build:H[k][h]=r
        if build:pair(H,i,j,-y[k]/2,z,-y[k]/2)
    for j,t in enumerate(d.w):
        x=t.real if mode else float(t.real)
        w=t.imag if mode else float(t.imag)
        for k,h,r in [(3*n,2*j,-1),(3*n+1,2*j+1,-1),(3*n+2,2*j,w),(3*n+2,2*j+1,-x)]:
            g[k]+=y[h]*r;g[h]+=y[k]*r
            if build:H[k][h]=r
    if build:
        for i in range(L):
            for j in range(i):H[j][i]=H[i][j]
    return g,(H if build else None)

def ninf(M):
    return max(sum(abs(x)for x in row).upper()for row in M.tolist())

def root(d,s,verbose=False):
    # Float steps and Newton corrections are proposals only.
    n=d.n
    edges=canon_edges(n,s)
    C,p=d.lift([d.A*x for x in s])
    z=[w+c for w,c in zip(d.w,C)]
    y=[float(x) for t in z for x in (t.real,t.imag)]+[float(n-1)]*(n//2)+[0.]*(n//2+3)
    for _ in range(8):
        g,H=kkt(d,edges,y,0)
        if max(map(abs,g))<2.e-11:break
        b=solve(np.array(H),np.array(g),assume_a='sym')
        y=[a-float(x)for a,x in zip(y,b)]
    B=inv(np.array(H))
    E=arb_mat(B.tolist())
    y=[arb(x)for x in y]
    for _ in range(6):
        g,_=kkt(d,edges,y,build=False)
        v=E*arb_mat(len(g),1,g)
        y=[(t-v[j,0]).mid()for j,t in enumerate(y)]
    # Verified contraction in a closed sup ball.
    g,H=kkt(d,edges,y)
    L=len(g)
    h=a('1e-23')
    err=ninf(E*arb_mat(L,1,g))
    assert err<h/4,(n,err)
    en=ninf(E)
    assert en<a('1e10'),en
    R=E*arb_mat(H)
    for i in range(L):R[i,i]-=1
    defect=ninf(R)
    assert defect<a(.1),(n,defect)
    assert defect+en*a('1e10')*h<a(.25)
    add=arb(0,h)
    Y=[x+add for x in y]
    z=[acb(Y[2*j],Y[2*j+1])for j in range(n)]
    lam=Y[2*n:3*n]
    if verbose:print('residual, inverse, defect',*[float(v)for v in (err,en,defect)])
    return z,lam

def winner(n,verbose=False):
    d=Inputs(n);m=n//2
    s=balanced(n)
    z,lam=root(d,s,verbose)
    ed=canon_edges(n,s)
    assert len(set(tuple(sorted(p))for p in ed))==n
    E={tuple(sorted(p))for p in ed}
    assert all(x>0 for x in lam)
    mu=arb(1)
    for i in range(n):
        for j in range(i):
            u=abs(z[i]-z[j])
            assert u>a(.021)
            if (j,i) not in E:assert u<2
            else:assert u.contains(2)
            mu*=u*u
    mu=(mu/n**n).log()
    assert mu>d.trial
    T=[];R=[]
    for j in range(m):
        i,l=ed[j]
        A=(z[i]-z[l])/2*d.w[j].conjugate()
        T.append(A.imag)
        assert A.real>a(.02).cos()
        i,l=ed[j+m]
        B=(z[i]-z[l])/2*d.mid[j].conjugate()
        R.append(B)
    for j in range(m):
        for k in [j,(j+1)%m]:
            y=(z[k]-z[k+m])/2*d.w[k].conjugate()
            assert (R[j]*y.conjugate()).real>a(.02).cos()
    energy=O
    for j in range(m):
        for i in range(j):
            k=j-i
            x=T[i]-T[j]
            energy+=x*x/2*(1/d.x.s[k]**2+1/d.x.s[m-k]**2)
    assert energy<a(.01)
    M=Secant(d,root=True).form(s,z,lams=lam)
    gram_check(M)
    return mu

if __name__=='__main__':
    start=perf_counter()
    for n in range(*map(int,sys.argv[1:])):
        v=winner(n)
        print(n,v,round(perf_counter()-start,3),flush=True)
