# /// script
# requires-python = ">=3.13"
# dependencies = ["numpy","scipy","python-flint"]
# ///
"""Compare force estimates with the full 3n+3 KKT enclosure beyond the SECANT range."""
import secant_root as sr
from flint import arb,acb,ctx
import value_even as ve
ctx.prec=224
class Full:
    def __init__(self,n):
        self.n=n
        a=arb.pi()/n
        self.A=n*(a/2).tan()
        self.eps=2*a.sin()/n
        self.w=[acb((2*j*a).cos(),(2*j*a).sin())for j in range(n)]
        self.mid=[v*acb(a.cos(),a.sin())for v in self.w]
    lift=sr.Inputs.lift

def check(n):
    assert 128<=n<=256 and n%2==0
    d=Full(n)
    s=sr.balanced(n)
    z,lam=sr.root(d,s)
    assert all(x>0 for x in lam)
    edges={tuple(sorted(t))for t in sr.canon_edges(n,s)}
    R=arb(1)
    for j in range(n):
        for i in range(j):
            a=abs(z[i]-z[j])
            assert a>arb('.021')
            if (i,j) in edges:assert a.contains(2)
            else:assert a<2
            R*=a*a
    L=(R/n**n).log()
    # Mean-free gauge: bound theta by .01 and its mean by 2e-7 from mean sin(theta)=0.
    theta=[];p=[]
    m=n//2
    centers=[(z[j]+z[j+m])/2 for j in range(m)]
    for j in range(m):
        h=(z[j]-z[j+m])/(2*d.w[j])
        E=(z[j+1]-z[j+m] if s[j]>0 else z[j]-z[(j+m+1)%n])/(2*d.mid[j])
        assert h.real>arb('.99998') and E.real>arb('.99')
        theta.append(h.imag.asin())
        v=n*(centers[(j+1)%m]-centers[j])/(d.w[j+1]-d.w[j])
        assert abs(v.imag)<arb('1.7') and abs(v.real)<1
        p.append(v.real)
    theta*=2
    S2=sum(abs((theta[j]-theta[i])/(d.w[j]-d.w[i]))**2 for j in range(n)for i in range(j))
    assert S2*n*n<1
    W2=arb(0)
    for l in range(3,n-2,2):
        u=sum(p[j]*d.w[j*l%n].conjugate()for j in range(m))/m
        t=arb.pi()/n
        gamma=(l-1)*(n-l-1)*t.sin()**2/(n*((l-1)*t).sin()*((l+1)*t).sin())
        W2+=gamma*(u.real*u.real+u.imag*u.imag)/2
    assert W2*n*n<1
    t=ve.proposal(n)
    L0=ve.check(n,t)[0]
    assert L.contains(L0)
    ratios=[]
    for pos in (0,len(t)//2,-1):
        u=t.copy()
        u[pos]=(u[pos]+arb(1)/(2**25)).mid()
        M,E,ns=ve.check(n,u)
        assert M.contains(L)
        z1,U,C=ve.sector(n,u)
        Y=(ve.forces(z1,True)[1]/n**n).log()
        assert Y<L and Y+E>L
        ratios.append(float((L-Y)/E))
    print(n,L,'S,W scaled',float(n*S2.sqrt()),float(n*W2.sqrt()),'loss / upper',ratios,flush=True)
if __name__=="__main__":
    for n in (128,130,132,180,222):check(n)
