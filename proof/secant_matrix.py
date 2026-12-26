# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint","numpy","scipy"]
# ///
"""Secant form with exact contact and gauge identities. All bound arithmetic uses Arb."""
from secant_inputs import *
from flint import fmpz_mat
import numpy as np
from scipy.linalg import cholesky
import sys
from time import perf_counter

def gram_check(M):
    """Prove -M positive definite from lower triangle by a dyadic-free integer Gram test."""
    n=len(M)
    F=np.zeros((n,n))
    for i,row in enumerate(M):
        F[i,:i+1]=[-float(row[j])for j in range(i+1)]
    F[np.diag_indices(n)]-=1.e-6
    L=cholesky(F,lower=True,check_finite=False)
    b=10**12
    Z=fmpz_mat([[int(x*b)for x in row]for row in L])
    Z=Z*Z.transpose()
    r=[O]*n
    for i in range(n):
        for j in range(i):
            u=abs(M[i][j]*(b*b)+Z[i,j])
            r[i]+=u;r[j]+=u
    for i in range(n):
        assert -M[i][i]*(b*b)-Z[i,i]>r[i]

def add(M,x,c):
    # update the lower triangle by c x x^t
    for i,v in x.items():
        t=c*v
        y=M[i]
        for j,u in x.items():
            if j<=i:y[j]+=t*u
def lin(x,y,t=1):
    z=x.copy()
    for i,a in y.items():z[i]=z.get(i,O)+a*t
    return z
def vec(i,j,x,y):
    return {2*i:x,2*i+1:y,2*j:-x,2*j+1:-y}
def pair(M,i,j,r,q,t):
    # r dx^2+2q dx dy+t dy^2
    if i<j:i,j=j,i
    u=2*i;v=2*j
    a=M[u];b=M[u+1];c=M[v];d=M[v+1]
    a[u]+=r;b[u]+=q;b[u+1]+=t
    c[v]+=r;d[v]+=q;d[v+1]+=t
    a[v]-=r;a[v+1]-=q;b[v]-=q;b[v+1]-=t
def canon_edges(n,s):
    m=n//2
    return [(i,i+m)for i in range(m)]+[((i+1)%n,i+m) if s[i]>0 else (i,(i+m+1)%n) for i in range(m)]

class Secant:
    def __init__(self,d,root=False):
        self.d=d;self.root=root
        self.n=n=d.n;self.m=m=d.m;v=d.a
        self.N=N=2*n if root else 2*n+1
        w=d.w
        M=self.start=[[O]*N for _ in range(N)]
        self.R=[];self.T=[];self.Q=[];self.Y=[];self.om=[]
        for j in range(n):
            l=(j+m)%n
            c=w[j].real/2;s=w[j].imag/2
            self.R.append(vec(j,l,-c,-s))
            self.T.append(vec(j,l,-s,c))
            # q + i p = ΔC exp(-i mu)/epsilon.
            y=n*d.mid[j].conjugate()/(4*d.x.s[1])
            def row(a,b):
                return {2*j:-a,2*j+1:-b,2*l:-a,2*l+1:-b,
                        2*((j+1)%n):a,2*((j+1)%n)+1:b,2*((l+1)%n):a,2*((l+1)%n)+1:b}
            self.Q.append(row(y.real,-y.imag))
            self.Y.append(row(y.imag,y.real))
        # gauges, exactly zero for either comparison
        add(M,{2*j:arb(1)for j in range(n)},-1)
        add(M,{2*j+1:arb(1)for j in range(n)},-1)
        add(M,{i:t for j in range(m)for i,t in self.T[j].items()},-4)
        # matched angle and crossing angle of the reference, and their differences
        a0=a(.02) if root else O
        assert d.tau>a0
        chi=((d.tau+d.delta+2*a0)/2).tan()
        r0=((d.tau+a0)/2).tan()
        self.g=a(.4)
        self.alpha=d.x.c[1]*(d.delta+a0)*(1+chi*chi)/(n*d.eps)
        self.pweight=self.g*chi*chi/(a(.57)*n)
        K=d.tau.tan()
        if root:
            C=(2*sum(1/a(i)for i in range(1,m))).sqrt()
            K+=a(.10)*C/(d.tau.cos()**3*n)
        # R1,R2 and two fixed terms in the q error bound
        for j in range(m):
            add(M,self.R[j],-2*a(.6)*n)
            add(M,self.T[j],2*n*(a(.6)*r0*r0+self.g*self.alpha**2/a(.4)))
        for i in range(m):
            for j in range(i):
                k=i-j
                # 4 copies, two separations k and m-k
                y=1/d.x.s[k]**2+1/d.x.s[m-k]**2
                add(M,lin(self.R[i],self.R[j],-1),-y)
                add(M,lin(self.T[i],self.T[j],-1),K*K*y)
        for i in range(m):
            r=lin(self.R[i+1],self.R[i],-1)
            add(M,r,2*self.g*chi**2/(a(.03)*n)*(a(n)/2)**2)
            self.om.append({j:x*n/2 for j,x in lin(self.T[i+1],self.T[i],-1).items()})
        self.caps=[(y,y.sin(),y.cos())for y in d.b]

    def form(self,s,z0,pf=None,lams=None):
        d=self.d;n,m=self.n,self.m;w=d.w
        M=[r[:] for r in self.start]
        root=self.root
        assert len(s)==n and all(s[j]*s[j+m]==-1 for j in range(m))
        for j in range(m):
            e=lin(self.Q[j],self.om[j],-s[j])
            add(M,e,-2*self.g/n)
            p=self.Y[j] if root else {**self.Y[j],2*n:pf[j]}
            add(M,p,2*self.pweight)
        # log secants
        value=arb(1);g=[acb(0)]*n
        for i in range(n):
            for j in range(i):
                k=min(i-j,n-(i-j))-1
                Z=z0[i]-z0[j]
                c=Z/(w[i]-w[j])
                if not root:value*=abs(Z)**2
                y,sb,cb=self.caps[k]
                assert y<P/2 and c.real>0
                h=1-(cb*c.real-sb*abs(c.imag))/abs(c)
                assert h<1 and h>0
                R=d.hi[k]/abs(c)
                limit=3/(1+2*R)
                L=(a(.70)+limit-abs(a(.70)-limit))/2-a('1e-12')
                K=1+2*h*(1+L)/((2-h)*(1-L))+a('1e-12')
                assert 0<L<1 and L*(1+2*R)<3 and 4*(1-L)*((K+L)*(2-h)-2*(1+L))>4*h*(1+L)**2
                u=1/Z
                if not root:g[i]+=2*u;g[j]-=2*u
                x=u.real;y=u.imag
                pair(M,i,j,-L*x*x+K*y*y,(L+K)*x*y,K*x*x-L*y*y)
        if not root:
            M[-1][-1]+=(value/n**n).log()-d.trial
            # Arbitrary contact multipliers chosen close to the tangent values.
            u=acb(0);q=[O]*n;p=[O]*n
            for j in range(n-1,-1,-1):
                y=u*d.eps*d.mid[j]
                q[j]=y.real;p[j]=-y.imag
                u+=g[j]
            F=sum(p[j]*d.mid[j].conjugate()for j in range(n))/n
            e=[s[j]*((q[j]-q[(j+m)%n])/2-2*(F*d.mid[j]).imag)/d.eps for j in range(n)]
            t=[(v*h).real for v,h in zip(g,w)]
            lm=[(t[j]+t[j+m])/2-d.x.c[1]*(e[j]+e[j-1]) for j in range(m)]
            lams=lm+[2*r for r in e[:m]]
        assert len(lams)==n
        for (i,j),l in zip(canon_edges(n,s),lams):
            pair(M,i,j,-l/4,O,-l/4)
            if not root:
                C=(z0[i]-z0[j])/2
                M[-1][-1]-=l*(abs(C)**2-1)
                v=l*C.conjugate()
                g[i]-=v;g[j]+=v
        if not root:
            for j in range(n):
                M[-1][2*j]+=g[j].real/2
                M[-1][2*j+1]-=g[j].imag/2
        return M

    def loser(self,s):
        d=self.d
        C,pf=d.lift([d.A*i for i in s])
        z=[u+v for u,v in zip(d.w,C)]
        M=self.form(s,z,pf=pf)
        gram_check(M)
def exclude(n):
    from secant_words import domain,bits
    d=Inputs(n);S=Secant(d)
    q=domain(n)
    for x in q[1:]:
        try:S.loser(bits(x,n//2))
        except Exception as e:
            print('fail',n,x,flush=True);raise
    return len(q)-1
if __name__=='__main__':
    from finite_box import pi_check
    pi_check()
    start=perf_counter()
    count=0
    for n in range(*map(int,sys.argv[1:])):
        k=exclude(n);count+=k
        print(n,k,round(perf_counter()-start,3),flush=True)
    print('strict exclusions',count)
