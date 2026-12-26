# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Chord, angle and multiplier bounds at 16 to 126."""
from flint import acb,arb,ctx
import json
from plain_verify import Data,P,O,a,Phi
I=acb(0,1)
with open('plain_chain.jsonl') as inp:records={x[0]:x[2][-1]for x in map(json.loads,inp)}
with open('secant_angles.json') as inp:angles=json.load(inp)

def inverse(u,side=1):
    # Return certified outer endpoint of Phi(r)<=u on one side of unity.
    v=arb(1);w=arb(2) if side>0 else a(.25)
    for j in range(52):
        h=(v+w)/2
        if Phi(h)>u:w=h
        else:v=h
    assert Phi(w)>u
    return w
def balanced(n):
    m=n//2;b=(m+1)//3
    s=[1]*b+[-1]*(m-2*b)+[1]*b
    return s+[-x for x in s]
class Inputs:
    def __init__(self,n):
        assert n in records and n%2==0 and 16<=n<=126
        self.n=n;self.m=m=n//2
        x=self.x=Data(n)
        d=self.D=a(records[n][1][0])/10000
        u=self.U=a(records[n][2][0])/10000
        bars=angles[str(n)]
        assert all(0<l<158 for l in bars)
        x.bounds(d,u,bars)
        v=self.a=x.a
        self.A=A=n*(v/2).tan()
        self.eps=e=2*x.s[1]/n
        self.B=x.B
        self.tau=tau=(1-d/(2*n)).acos()
        self.rlo=inverse(u,-1)
        self.rhi=inverse(u)
        self.hi=[min(1/x.s[k],k*x.s[1]*inverse(u/k)/x.s[k])for k in range(1,m+1)]
        self.b=[a(l)/100 for l in bars]
        self.b[0]=min(self.b[0],tau+(x.s[1]*self.rhi/2).asin())
        self.b[-1]=min(self.b[-1],tau)
        self.delta=dl=max(abs(2*(x.s[1]*z/2).asin()-v).upper()for z in (self.rhi,self.rlo))
        self.Te=((tau+dl)/2).tan()
        assert tau+dl<a(.3) and v+dl<a(.4)
        self.bv=2/(n*min(r.lower()for r in x.g[3:n-2:2]))
        self.cv=1+arb(n)/(2*(n-4))
        self.gm=max(r.upper()for r in x.g[3:n-2:2])
        self.g2=sum(r**2 for r in x.g).sqrt()
        self.H=d+n*n*(x.ell-1)
        self.pinf=pp=n*(self.rhi-1)/a(2).sqrt()+self.H/2
        self.qinf=n*x.s[1]*self.rhi**2/(2*tau.cos())+tau.tan()*pp
        self.w=[acb(x.c[j],x.s[j])**2 for j in range(n)]
        self.mid=[y*acb(x.c[1],x.s[1])for y in self.w]
        t=A-e/12
        C,p=self.lift([t*g for g in balanced(n)])
        assert max(abs(y).upper()for y in p)<a(.5)
        z=[a0+b0 for a0,b0 in zip(self.w,C)]
        y=arb(1)
        for i in range(n):
            for j in range(i):
                y*=abs(z[i]-z[j])**2
        self.trial=(y/n**n).log()
        assert self.trial>self.B-a(.56)/n**2
    def lift(self,q):
        mid=self.mid
        c=sum(x*t.conjugate()for x,t in zip(q,mid))/self.n
        p=[2*(c*t).imag for t in mid]
        out=[acb(0)]
        for x,y,t in zip(q,p,mid):
            out.append(out[-1]+self.eps*acb(x,y)*t)
        assert out.pop().contains(0)
        center=sum(out)/self.n
        return [x-center for x in out],p
if __name__=='__main__':
    worst=O
    for n in range(16,128,2):
        d=Inputs(n)
        worst=max(worst,(d.B-d.trial)*n**2)
    print('trial loss factor',worst)
