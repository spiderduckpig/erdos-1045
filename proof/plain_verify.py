# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Independent proof checker for the missing matching at orders 16 to 126."""
import json,sys
from flint import arb,ctx
ctx.prec=150
P=arb.pi()
O=arb(0)
def a(x):return arb(str(x))
def Phi(r):return r-1-r.log()

def scalar(c,R,h):
    """Nonnegativity on (0,R] x [0,h]. Test boundary and stationary roots."""
    x,i,e,t=c
    assert t>0 and R>=1 and h>0
    assert x+t*(a(".5") if R==1 else Phi(R)/(R-1)**2)>0,(x,i,e,t)
    def quad(A,B,C,b=None):
        def test(r):
            if r>R:return
            assert r>0
            if b is not None and (b>r or b<(1-h)*r):return
            assert t*Phi(r)+A*r*r+B*r+C>0,(c,R,h,A,B,C,b,r)
        test(R)
        D=B+t
        ds=D*D+8*A*t
        if ds<0:return
        assert ds>=0
        w=ds.sqrt()
        # For a positive stationary root, 2t/r=D +- sqrt(D^2+8At).
        for z in [D+w,D-w]:
            if z<2*t/R:continue
            assert z>0
            test(2*t/z)
    quad(x+(i-x)*h*(2-h),-2*x+(e+2*x)*h,x)
    if x<=i or abs(e+2*x)>2*abs(x-i)*R:return
    assert x>i,(c,R,h)
    b=(e+2*x)/(2*(x-i))
    quad(i,e,x-(x-i)*b*b,b)

def price(x):
    s,c=x.sin_cos()
    L=s*s/c;R=L+100
    for _ in range(48):
        y=(L+R)/2
        if y*(1+c/y).log()>s*(P/2-x):R=y
        else:L=y
    assert R>s*s/c and R*(1+c/R).log()>s*(P/2-x)
    return R

class Data:
    def __init__(self,n):
        self.n=n
        assert n%2==0 and 16<=n<=126
        self.m=m=n//2
        self.a=v=P/n
        self.s=s=[(j*v).sin() for j in range(n)]
        self.c=c=[(j*v).cos() for j in range(n)]
        s[m]=arb(1);c[m]=O
        self.ell=1/(v/2).cos()
        self.t=[arb(2)/n]*(m-1)+[arb(1)/n]
        def R(h,k):
            return s[1]/s[k]*((k*h*v).sin()/s[h] if h else arb(k))
        self.ab=[]
        for h in range(1,m+1):
            line=[]
            for k in range(1,m+1):
                f=R(h+1,k);g=R(h-1,k)
                line.append(((f+g)/2,(f-g)/2))
            self.ab.append(line)
        self.g=g=[O]*n
        for h in range(3,n-2,2):g[h]=(h-1)*(n-h-1)*s[1]**2/(n*s[h-1]*s[h+1])
        self.c1=2*sum(g)/P**2
        self.c2=max((4*n**3*s[h]**2*g[h]/(h*(n-h))).upper() for h in range(3,n-2,2))
        self.M=[O]+[price(j*v)for j in range(1,m)]
        u=(m+1)//3;A=n*(v/2).tan()
        def f(h):
            return (2*A/n/s[h])**2*(3-2*sum((2*h*r*v).cos() for r in (u,m-2*u,u)))
        def b(k):return k*(n-k)*s[1]**2/(n*s[k]**2)
        self.B=sum(f(h)*g[h]for h in range(3,n-2,2))/2
        E=2*b(2)*f(1)+sum(f(h)*b(h+1) for h in range(3,n-2,2))/2
        L=2*max(O,f(1).upper()).sqrt()
        assert L<a(.5)
        rho=(A+L)/n
        self.trial=self.B*(1-2*s[1]/(12*n*A))**2-E*rho**2/(2*(1-rho**2))

    def bounds(self,D,U,bs):
        n,m,s=self.n,self.m,self.s
        caps=[]
        if D is None:
            assert bs is None
            return [(1/s[k],arb(2)) for k in range(1,m+1)]
        assert 0<D<n*n and U>0 and len(bs)==m
        E=(D+n*n*(self.ell-1))/n
        for k,B in enumerate(bs,1):
            u=s[k]/s[1]
            R=min(1/s[k],(k+U+(2*k*U).sqrt())/u)
            if not B:caps.append((R,arb(2)));continue
            b=a(B)/100
            assert b>0 and b<P/2
            sb,cb=b.sin_cos()
            # f=(1_{j<k}-k/n) exp(i(t_j-b)) - u/n exp(-ib).
            r=[];y=[]
            for j in range(n):
                g=int(j<k)-arb(k)/n
                t=(2*j+1-k)*self.a
                r.append(g*g+(u/n)**2-2*(u/n)*g*t.cos())
                y.append(g*(t-b).sin()+u*sb/n)
            al=(self.ell*sum(r)/(2*E)).sqrt()
            p=[w+x/(2*al) for w,x in zip(y,r)]
            mean=sum(p)/n
            V=sum((x-mean)**2 for x in p)
            assert 2*al*E+(2*U*V).sqrt()+U*max((x-mean).upper()for x in p)<(1-D/(n*n))*u*sb,(n,k,B,D,U)
            caps.append((R,1-cb))
        return caps

    def dual(self,D,mu,caps,cert,target):
        n,m=self.n,self.m
        s,c=self.s,self.c
        goal,y,xi=cert
        assert goal>0 and len(xi)==2*m
        ub=a(goal)/10000
        total=O;d=O;Z=O
        layers=[[O]*4 for _ in range(m)]   # X,I,E,T
        psd=[[O]*3 for _ in range(m)]      # coefficient of u, v, w (off-diagonal coefficient includes 2)
        def put(h,u,v,weight):
            f=psd[h-1];f[0]+=weight*u*u;f[1]+=2*weight*u*v;f[2]+=weight*v*v
        if target=='D':d-=2
        else:
            assert target=='U'
            layers[0][3]-=arb(2)/n
        for k in range(m):
            x=arb(xi[k])/10**13;i=arb(xi[k+m])/10**13
            layers[k][0]+=x;layers[k][1]+=i;Z-=x
            for h,row in enumerate(self.ab,1):
                A,B=row[k]
                put(h,A,B,-x)
                put(h,B,A,-i)
        for name,v in y:
            w=arb(v)/10**13
            assert w>=0
            if name=='edge':
                layers[0][2]+=w;d-=w
                total+=w*n*n*(self.ell-1)/2
            elif name=='log':
                for r,t in zip(layers,self.t):
                    r[3]+=w*t;r[2]-=w*t;d+=w*t
                total-=w*mu/2
            elif name=='mean':
                Z+=w;d-=w*(D/(n*n) if D is not None else 1)
            elif name=='far':
                layers[-1][0]+=w;layers[-1][1]+=w;layers[-1][2]-=w;d-=w
            elif name=='projection':
                # BRIDGE (8) at h=2: w'_{n-1} is (1,-1) Omega_2 (1,-1)^t / 2.
                put(2,1,-1,w/2)
                Z+=w*a(.81)
                d-=w*a(1.62)
            elif name[0]=='split':
                _,k,h=name
                assert 0<h<k<=m
                layers[k-1][2]+=w
                for j in (h,k-h):
                    v=w*s[j]/s[k]
                    layers[j-1][2]-=v*c[k-j]
                    layers[j-1][3]-=v*self.M[k-j]
            elif name[0]=='R':
                _,h=name
                assert 2<=h<=m and h%2==0 and D is not None
                A,B=self.ab[h-1][-1]
                put(h,A,B,w)
                d-=2*w*D/n**2
            elif name[0]=='box':
                _,l,r=name
                l=a(l);r=a(r)
                assert 0<l<1 and 0<r<1 and D is not None
                total+=w*self.B
                for h in range(1,m+1):
                    psd[h-1][2]+=w*(1-r)*self.g[h]
                    if h%2==0:
                        A,B=self.ab[h-1][-1]
                        put(h,B,A,-w*self.c2*h*(n-h)/(4*r*(1-l)*n**3))
                d-=2*w*D*self.c1/(4*r*l)
            else:raise ValueError(name)
        assert d>=0 and Z>=0 and total<ub,(n,d,Z,total,ub)
        for h,(p,q,r) in enumerate(psd,1):
            if h==1:assert p+q+r>=0
            else:
                assert p>=0 and r>=0,(n,h,p,q,r)
                if h<m:assert 4*p*r>=q*q,(n,h,p,q,r)
        for k,(c,(R,H)) in enumerate(zip(layers,caps),1):
            scalar(c,R,H)
        return ub

def verify(n,mu,steps,verbose=False):
    q=Data(n)
    mu=a(mu)/10**6
    assert q.trial>mu,(n,q.trial,mu)
    D=U=None
    for bs,dx,ux in steps:
        caps=q.bounds(D,U,bs)
        d=q.dual(D,mu,caps,dx,'D');u=q.dual(D,mu,caps,ux,'U')
        if verbose:print(n,'step',float(d),float(u))
        D,U=d,u
    L=a(.72);R=a(1.5);s=q.s[1]
    assert U<a(.09) and D<a(.16) and n*D<a(9.5)
    assert Phi(L)>U/2 and Phi(R)>U and 2*s*R<1
    gap=2*n*s*s*L*L*(1-s*s*R*R/2)
    assert D<gap
    print(n,len(steps),round(float(D),5),round(float(U),5),round(float(gap),6),flush=True)

if __name__=='__main__':
    ns=[]
    for line in open(sys.argv[1] if len(sys.argv)>1 else 'plain_chain.jsonl'):
        n,mu,steps=json.loads(line)
        ns.append(n)
        verify(n,mu,steps)
    assert ns==list(range(16,128,2))
    print('all 56 orders passed')
