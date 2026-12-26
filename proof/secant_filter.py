# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Proof of the sign thresholds by continuous norm bounds and a spectral secant test."""
from secant_inputs import *
from functools import lru_cache

def cutoff(n):
    assert 16<=n<=126 and n%2==0
    if n<=32:return None
    if n==34:return 70
    if n==36:return 55
    if n<=40:return 48
    if n<=46:return 43
    return 52

def moments(z):
    n,m=z.n,z.m
    x=z.x
    def stack(a,b):
        return (a*a,b*b,a*b)
    t=[]
    for h,row in enumerate(x.ab,1):
        out=[]
        for k,(u,v) in enumerate(row,1):
            if h%2==0:
                u=(x.a*(k*h)).cos();v=(x.a*(k*h)).sin()*x.c[k]/x.s[k]
            out.append(stack(u,v))
        t.append(list(zip(*out)))
    return t

def spectral(z,mm,x,Lmax=a(.79),la=a(.95),cost=a(.3),pen=a(2.5)):
    n=z.n
    A=B=None
    lam=la/x
    f=[];g=[]
    for t,r,b in zip(z.x.t,z.hi,z.b):
        h=1-(b+x.asin()).cos()
        assert b+x.asin()<P/2
        L=min(Lmax,(3/(1+2*r/(1-x))).lower()-a('1e-30'))
        K=1+2*h*(1+L)/((2-h)*(1-L))+a('1e-30')
        assert 0<L<1 and K<lam and L*(1+2*r/(1-x))<3
        l=(L*lam/(lam+L)-lam*x*x)/(1-x*x)**2
        k=(K*lam/(lam-K)+lam*x*x)/(1-x*x)**2
        f.append(l*t);g.append(k*t)
    rows=[]
    def dot(v,w):return sum(x*y for x,y in zip(v,w))
    ma=sum(z.x.t)
    for j,(u,v,w) in enumerate(mm,1):
        a0=dot(g,v)-dot(f,u)
        b0=dot(f,w)-dot(g,w)
        c0=dot(g,u)-dot(f,v)
        if j%2==0:
            d=arb(j)*(n-j)/n
            Y=(a0-ma)/d-pen
            V=(c0-ma)/d+pen*z.tau.tan()**2
            assert Y<0
            r=-(V-(b0/d)**2/Y)
            A=r.lower() if A is None else min(A,r.lower())
        elif j==1:
            cost=max(cost,((a0+c0-2*b0)/2).upper()+a(.003))
        else:
            cost=max(cost,(c0/2).upper()+a(.01))
            rows.append((a0,b0,c0,z.x.g[j]))
    for u,v,w,t in rows:
        assert 2*cost>w
        r=-(u+v*v/(2*cost-w))/t
        B=r.lower() if B is None else min(B,r.lower())
    return A,B,cost

def test(z,mm,lo,p,vl=.79,lag=.95,cap=.3,pen=2.5):
    n=z.n;v=z.a
    A=z.A;d=z.D;u=z.U
    tau=z.tau;tt=tau.tan();Te=z.Te;dl=z.delta
    c=z.x.c[1];eps=z.eps
    b=z.bv;cv=z.cv;gm=z.gm
    # q* = f, p≥rms J f≥lo
    assert 0<=lo<A and p>=lo
    ginf=z.g2*(A*A-lo*lo).sqrt()
    Vf=min(z.B,gm*(A*A-lo*lo)/2)
    sd=gm*A/2
    x=(A+a(2).sqrt()*p)/n
    E=min(cv*Vf+p*p/2,A*A/2)
    F=x*n*E.sqrt()
    As,Bs,Cs=spectral(z,mm,x,a(vl),a(lag),a(cap),a(pen))
    et=(a(n)/(n-2)).sqrt();om=(a(8)/n).sqrt();eh=et/tau.cos()
    S1=c*dl*(1+Te*Te)/(eps*n)*et+Te*om*tt
    kap=(v+dl)/(v+dl).sin()
    qi=z.qinf
    c0=a(2).sqrt()*p*(1+Te*Te)/2
    S1+=c0*eh*(1+kap*eps*qi/2)/n
    p1=c0*kap*eps/2
    eq=Te+p1
    assert eq<1
    xi=[(om+S1)/(1-eq),eq*(b*n).sqrt()/(1-eq),n*p1*p/(1-eq)]
    M=[[O]*3 for _ in range(3)]
    def add(c,x):
        for i in range(3):
            for j in range(3):M[i][j]+=c*x[i]*x[j]
    M[0][0]=-As;M[1][1]=-Bs
    M[2][2]=F*F/(2*(1-x*x))+a(.56)
    add(Cs,xi)
    M[0][2]+=2*F/(1-x*x)*(1+a(1.3)*tt)+sd*a(8*n).sqrt()/tau.cos()
    M[1][2]+=2*F*x/(1-x*x)*cv.sqrt()
    for i in range(3):M[i][2]+=a(2).sqrt()*F*x/(1-x*x)*xi[i]
    H=2*(1-(v+dl).cos())/eps
    M[0][0]+=ginf*(8/(tau.cos()**2*eps*n**3)+a(.53)*H*eh**2/n**2)
    pk=[xi[0]/n,xi[1]/n+(b/n).sqrt(),p+xi[2]/n]
    for i in range(3):M[0][i]+=ginf*eh*pk[i]/tau.cos()
    pk[0]+=qi*eh/(n*n)
    add(ginf*eps*n*n/(2*(1+(v+dl).cos())*tau.cos()),pk)
    a0=-M[0][0];b0=-M[1][1];h=(M[0][1]+M[1][0])/2
    g=M[0][2]+M[2][0];f=M[1][2]+M[2][1];r=M[2][2]
    D=a0*b0-h*h
    assert a0>0 and b0>0 and D>0,(n,lo,p,a0,b0,D)
    return r+(b0*g*g+2*f*g*h+a0*f*f)/(4*D),Vf

def filter_order(n,count=40,verbose=0):
    z=Inputs(n)
    if cutoff(n) is None:return O
    mm=moments(z)
    loss=O
    for j in range(count):
        lo=z.A*j/count;p=z.A*(j+1)/count
        L,V=test(z,mm,lo,p)
        if L<n*n*(z.B-V):continue
        if verbose:print(n,j,float(p),float(L))
        loss=max(loss,L.upper())
    return loss
if __name__=='__main__':
    import sys
    for n in range(*map(int,sys.argv[1:])):
        if n%2:continue
        v=filter_order(n)
        print(n,round(float(v),5),cutoff(n),flush=True)
        assert cutoff(n) is None or v<cutoff(n)
