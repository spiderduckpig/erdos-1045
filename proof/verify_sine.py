# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Independent Arb check of the global gap certificate in SINE.md.

The search code is not imported. Only the standard library, python-flint
and the JSON list of rational certificate data are needed.
"""
import sys,json,itertools,hashlib
from pathlib import Path
from flint import arb,acb,arb_mat,ctx
if not __debug__:raise RuntimeError("assertions must be enabled")
ctx.prec=200
ctx.threads=1
PI=arb.pi()
ZERO=arb(0)
ONE=arb(1)
HALF=ONE/2

def words(n):
    for mask in range(1<<(n-1)):
        ends=[0]+[j+1 for j in range(n-1) if mask>>j&1]+[n]
        c=tuple(b-a for a,b in zip(ends,ends[1:]))
        if len(c)<3 or len(c)%2==0:continue
        if all(c<=v[i:]+v[:i] for v in [c,c[::-1]] for i in range(len(c))):yield c

def vec(n,k=None,scale=1):
    return tuple(scale*int(j==k) for j in range(n))
def sub(x,y):return tuple(a-b for a,b in zip(x,y,strict=True))
def add(x,y):return tuple(a+b for a,b in zip(x,y,strict=True))
def mul(x,a):return tuple(t*a for t in x)
def dot(x,y):return sum((a*b for a,b in zip(x,y,strict=True)),0)
def equal_mod(x,A):
    return x==mul(A,x[0])

class Graph:
    def __init__(self,c):
        n=sum(c);h=len(c);self.n=n;self.c=c;self.h=h
        J=list(itertools.accumulate((0,)+c))
        blocks=[tuple(range(a,b)) for a,b in zip(J,J[1:])]
        self.blocks=blocks
        self.A=tuple((-1)**J.index(i) if i in J else 0 for i in range(n))
        self.J=J[:-1]
        z=[];r=vec(n)
        for j,b in enumerate(blocks):
            r=add(r,vec(n,b[0],(-1)**j))
            z.extend([sub(r,vec(n,i,(-1)**j)) for i in b])
        assert r==self.A
        order=[v for j in range(h) for v in blocks[2*j%h]]
        assert sorted(order)==list(range(n))
        self.order=order
        self.Z=[z[i] for i in order]
        self.coord={i:order.index(i) for i in range(n)}
        self.edges={}
        for j,b in enumerate(blocks):
            for v in b:
                e=tuple(sorted((self.coord[v],self.coord[J[(j+1)%h]])))
                assert e[0]!=e[1] and e not in self.edges
                self.edges[e]=v
                X=self.chord(*e)
                assert any(equal_mod(sub(X,vec(n,v,s)),self.A) for s in [-1,1])
        self.pairs=[e for e in itertools.combinations(range(n),2) if e not in self.edges]
        assert len(self.edges)==n
    def chord(self,i,j):return sub(self.Z[j],self.Z[i])
    def interval(self,i,k):
        # Ordered boundary arc with monotone slots in a single half-turn.
        n=self.n
        assert 0<=i<n and 1<=k<n
        I=tuple(self.order[(i+a)%n] for a in range(k))
        B=tuple((j-I[0])%n for j in I)
        assert sorted(B)==list(B) and B[-1]<n
        choices={1,-1}
        for l,j in enumerate(I):
            J=I[0]+B[l]
            u1=vec(n,J%n,(-1)**(J//n))
            u2=vec(n,(J+1)%n,(-1)**((J+1)//n))
            dx=self.chord((i+l)%n,(i+l+1)%n)
            choices={s for s in choices if equal_mod(sub(dx,mul(sub(u2,u1),s)),self.A)}
        assert choices
        return I,B
    def pair(self,i,k):
        assert 0<=i<self.n and 1<=k<self.n
        return tuple(sorted((i,(i+k)%self.n)))
    def check_cross(self,i,k,U,V):
        n=self.n
        dx=self.chord(*self.pair(i,k))
        assert any(set(U)<=set(b) for b in self.blocks)
        assert any(set(V)<=set(b) for b in self.blocks)
        for a in range(n):
            b=a+len(U);l=b+len(V)
            if set(U)!={s%n for s in range(a,b)} or set(V)!={s%n for s in range(b,l)}:continue
            assert l-a<n
            t=lambda r:vec(n,r%n,(-1)**(r//n))
            target=add(sub(t(a),t(b)),t(l))
            if any(equal_mod(sub(dx,mul(target,s)),self.A) for s in [1,-1]):return
        raise ValueError(("incorrect cross representation",i,k,U,V))
    def solve_root(self,center):
        n=self.n;A=self.A
        def evaluate(x):
            u=[acb(0,t).exp() for t in [ZERO]+x[:-2]]
            L=acb(x[-2],-x[-1])
            z=[dot(row,u) for row in self.Z]
            m=[acb(0) for j in range(n)]
            P=[[acb(0) for _ in range(n)] for _ in range(n)]
            for i,j in self.pairs:
                coef=self.chord(i,j)
                a=[l for l in range(1,n) if coef[l]]
                r={l:coef[l]*u[l]/(z[j]-z[i]) for l in a}
                for l in a:
                    m[l]+=r[l]
                    for k in a:P[l][k]+=r[l]*r[k]
            R=[A[l]*u[l] for l in range(n)]
            total=sum(R)
            M=[a-L*b for a,b in zip(m,R)]
            val=[-a.imag for a in M[1:]]+[total.real,total.imag]
            J=[]
            for l in range(1,n):
                row=[(P[l][j]-int(l==j)*M[l]).real for j in range(1,n)]
                J.append(row+[R[l].imag,-R[l].real])
            J.append([-a.imag for a in R[1:]]+[ZERO,ZERO])
            J.append([a.real for a in R[1:]]+[ZERO,ZERO])
            return arb_mat([[a] for a in val]),arb_mat(J),z
        y=center[1:]+[ZERO,ZERO]
        f0,J0,_=evaluate(y)
        i,j=self.J[1]-1,self.J[2]-1
        M=arb_mat([[J0[l,n-1],J0[l,n]] for l in (i,j)])
        b=M.solve(arb_mat([[-f0[i,0]],[-f0[j,0]]]))
        y[-2:]=[b[0,0].mid(),b[1,0].mid()]
        y=[t.mid() for t in y]
        for _ in range(3):
            f,J,_=evaluate(y)
            dy=J.solve(f)
            y=[(r-dy[i,0]).mid() for i,r in enumerate(y)]
        rad=arb('1e-36')
        box=[t+arb(0,rad) for t in y]
        f,J,_=evaluate(y)
        _,K,z=evaluate(box)
        inv=J.inv()
        L=inv*f
        I=arb_mat([[int(i==j) for j in range(n+1)] for i in range(n+1)])
        R=I-inv*K
        for i in range(n+1):
            assert abs(L[i,0])<rad/10
            assert sum(abs(R[i,j]) for j in range(n+1))<ONE/10
        for i,j in self.pairs:assert 0<abs(z[i]-z[j])<1
        F=sum(abs(z[i]-z[j]).log() for i,j in self.pairs)
        mu=2*F+n*(n-1)*arb(2).log()-n*arb(n).log()
        return [ZERO]+box[:-2],mu

def phi(x):return x-1-x.log()
def psi(x,b):return (x.sin()/b.sin()).log()+(b-x)*x.cos()/x.sin()
def residual_bound(x,b):
    # Endpoint secant for -log(sin u / u).
    if abs(x-b)>arb('1e-15'):
        return (psi(x,b)-phi(b/x))/(b-x)**2
    r=x.max(b)
    return (1/r.sin()**2-1/r**2)/2
def lower_bound(x,b):
    assert 0<x<PI/2
    if abs(x-b)>arb('1e-15'):return psi(x,b)/(b-x)**2
    return 1/(2*x.max(b).sin()**2)
def cos_bound(x):
    b=PI/3
    if abs(x-b)>arb('1e-15'):
        return ((x.cos()/b.cos()).log()-x.tan()*(b-x))/(b-x)**2
    return 1/(2*x.max(b).cos()**2)

def outer(M,w,x):
    for i,a in enumerate(x):
        if not a:continue
        u=w*a
        for j,b in enumerate(x):
            if b:M[i][j]+=u*b

def test_pd(M,basis,grad=None,constant=None,shift=ZERO):
    # Column reduction to the exact tangent space of the affine equations.
    B=arb_mat([list(v) for v in basis]).transpose()
    H=B.transpose()*arb_mat(M)*B
    if constant is not None:
        L=[-dot(v,grad)/2 for v in basis]
        H=arb_mat([row+[q] for row,q in zip(H.tolist(),L)]+[L+[constant]])
    A=H.tolist();d=len(A)
    for i in range(d):
        A[i][i]-=shift
        assert A[i][i]>0,(i,A[i][i])
        for j in range(i+1,d):
            t=A[j][i]/A[i][i]
            for k in range(i+1,d):A[j][k]-=t*A[i][k]

class Bound:
    def __init__(self,row,winner):
        self.g=G=Graph(tuple(row['c']))
        self.winner=winner
        self.n=n=G.n
        self.den=den=row['den']
        assert isinstance(den,int) and den>0
        assert len(row['t'])==n-1 and all(isinstance(t,int) for t in row['t'])
        t=[ZERO]+[arb(x)/den for x in row['t']]
        if G.h==3:
            for j,a in enumerate(G.J):t[a]=PI*j/3
        if winner:
            t,self.mu=G.solve_root(t)
        self.t=t
        self.q=q=sub(t[1:]+[PI],t)
        assert all(r>0 for r in q)
        self.cost=ZERO
        self.grad=[ZERO]*n
        self.M=[[ZERO for _ in q] for _ in q]
        self.W={}
        self.fixed=set(G.blocks) if G.h==3 else set()
        self.legal=set()
        # Entire single blocks and all of their subintervals obey the cap.
        for b in G.blocks:
            for i in range(len(b)):
                for j in range(i+1,len(b)+1):self.legal.add(b[i:j])
        # Additional arcs must lie in a single half-turn.
        for i in range(n):
            for k in range(1,n):
                I=tuple(G.order[(i+a)%n] for a in range(k))
                z=[(u-I[0])%n for u in I]
                if z!=sorted(z):break
                G.interval(i,k)
                self.legal.add(tuple(sorted(I)))
        self.s={K:sum(q[j] for j in K)/2 for K in self.legal}
        self.vec={K:tuple(HALF if j in K else ZERO for j in range(n)) for K in self.legal}
        self.cap={K:PI/6 if any(set(K)<=set(b) for b in G.blocks) else PI/3 for K in self.legal}
        self.total={e:0 for e in G.edges|dict.fromkeys(G.pairs)}
        self.stats={typ:0 for typ in 'ABCTFZQ'}
    def lin(self,w,X):
        self.grad=add(self.grad,mul(X,w))
    def charge(self,K,w):
        assert K in self.legal
        self.W[K]=self.W.get(K,ZERO)+w
    def logsin(self,K,w):
        self.charge(K,w)
        self.lin(w/self.s[K].tan(),self.vec[K])
    def pay_phi(self,K,w):
        # pay w*Phi(S/S*) with w*Psi(S*,S) less a quadratic rebate
        self.charge(K,-w)
        outer(self.M,w/6,self.vec[K])
    def span(self,L,z,v,u):
        # H=sum a_i q_i/2 from a disjoint positive partition. L lists (block,weight).
        self.lin(-u*z.cos()/z.sin(),mul(v,HALF))
        for key,a in L:self.pay_phi(key,u*a*self.s[key]/z)
        # 0<=v_i<=2, H=sum v_i q_i/2.
        assert all(k in [0,1,2] for k in v)
        a=sum(sorted((max(v[i] for i in block) for block in self.g.blocks),reverse=True)[:3])
        assert 0<a<=6
        if a<6:
            outer(self.M,-u*residual_bound(z,PI*a/6),mul(v,HALF))
        else:
            # Split the two endpoint logarithms.
            outer(self.M,-u*arb(117)/1000,mul(v,HALF))
            for i,t in enumerate(v):
                if t<2:self.pay_phi((i,),u*(2-t)*self.s[(i,)]/(PI-z))
    def loss(self,T,r,w):
        assert 0<T<1 and r>=0
        if r==0:return ZERO
        R=1+(r-1)*T
        self.cost+=w*((1-T).log()-R.log()+r*T/(1-T)*(r/R).log())/2
        return w*r/(2*(1-T))
    def arc(self,i,k,r,order,w):
        G=self.g;n=self.n
        I,B=G.interval(i,k)
        U=lambda a,b:tuple(sorted(I[a:b]))
        K=U(0,k)
        gamma={j:tuple(sorted((I[0]+v)%n for v in range(B[j-1]+1,B[j]))) for j in range(1,k) if B[j]>B[j-1]+1}
        # Reconstruct one order from its lexicographic permutation number.
        assert isinstance(order,int) and order>=0
        permutation=next(itertools.islice(itertools.permutations(sorted(gamma)),order,None))
        self.cost+=w*(2*self.s[K].sin()).log()
        self.logsin(K,w)
        if not permutation or r==0:return
        inserted=[]
        parts=[]
        for j in permutation:
            L=[0]+[l for l in inserted if l<j]+[j]
            R=[j]+[l for l in inserted if l>j]+[k]
            for a,b in zip(L,L[1:]):
                for e,f in zip(R,R[1:]):
                    terms=[(U(a,b),1),(U(e,f),1),(gamma[j],1)]
                    if b<e:terms.append((U(b,e),2))
                    terms.extend((gamma[l],2) for l in inserted if a<l<f)
                    v=[0]*n
                    for W,number in terms:
                        for slot in W:v[slot]+=number
                    z=dot(v,self.q)/2
                    assert 0<z<PI
                    t=4*z.sin()/self.s[K].sin()**2
                    for key,_ in terms[:3]:t*=self.s[key].sin()
                    assert t>0
                    parts.append((t,terms,z,v))
            inserted=sorted(inserted+[j])
        b=self.loss(sum(p[0] for p in parts),r,w)
        for t,terms,z,v in parts:
            u=b*t
            self.logsin(K,2*u)
            for key,_ in terms[:3]:self.logsin(key,-u)
            self.span(terms,z,v,u)
    def cross(self,i,k,r,x,y,w):
        a=tuple(x);b=tuple(y)
        self.g.check_cross(i,k,a,b)
        P=self.s[a];Q=self.s[b];H=P+Q
        assert 0<H<PI/2
        if r==0:return
        T=8*P.sin()*Q.sin()*H.cos()
        u=T*self.loss(T,r,w)
        self.logsin(a,-u);self.logsin(b,-u)
        v=add(self.vec[a],self.vec[b])
        self.lin(u*H.tan(),v)
        outer(self.M,-u*cos_bound(H),v)
    def smooth(self,i,k,r,b,w):
        G=self.g;n=self.n
        assert isinstance(r,int) and isinstance(b,int) and b>0
        H=G.chord(i,(i+k)%n)
        D=add(H,mul(G.A,arb(r)/b))
        U=[acb(0,t).exp() for t in self.t]
        dist=abs(dot(D,U))**2
        assert dist>0
        self.cost+=w*dist.log()/2
        for j,l in itertools.combinations(range(n),2):
            if D[j]==0 or D[l]==0:continue
            p=w*D[j]*D[l]/dist
            z=self.t[l]-self.t[j]
            I=set(range(j,l))
            if p>0:
                k0=min(3,sum(bool(I&set(block)) for block in G.blocks))
            else:
                assert p<0
                k0=max(0,3-sum(not set(block)<=I for block in G.blocks))
            end=PI*k0/3
            t=end-z
            if abs(t)>arb('1e-15'):
                bound=(end.cos()-z.cos()+t*z.sin())/t**2
            else:
                bound=-z.max(end).cos()/2 if p>0 else -z.min(end).cos()/2
            v=tuple(int(a in I) for a in range(n))
            self.lin(-p*z.sin(),v)
            outer(self.M,-p*bound,v)
    def transfer(self,K,x,y,w):
        K,x,y=map(tuple,(K,x,y))
        assert tuple(sorted(x+y))==K
        z=self.s[K]
        self.charge(K,w)
        self.pay_phi(x,w*self.s[x]/z)
        self.pay_phi(y,w*self.s[y]/z)
        outer(self.M,-w*residual_bound(z,self.cap[K]),self.vec[K])

    def displaced(self,key,j,w):
        K=tuple(key)
        x=self.s[K];z=x*j/100
        assert 0<z<PI/2
        L=lower_bound(z,self.cap[K])
        self.charge(K,-w)
        self.cost+=w*(psi(z,x)-L*(x-z)**2)
        self.lin(w*(1/z.tan()-1/x.tan()-2*L*(x-z)),self.vec[K])
        outer(self.M,w*L,self.vec[K])
    def closure(self,pivot,a,w):
        h=self.g.h;n=self.n
        assert 0<=pivot<=h and 0<=a<12
        # Use either a corner or the mean of all corners as pivot.
        rows=[tuple(ONE if j<i else ZERO for j in range(n)) for i in self.g.J]
        t=[self.t[i] for i in self.g.J]
        def range_at(i,j):
            d=abs(i-j)
            mn=PI*max(0,3-(h-d))/3
            mx=PI*min(3,d)/3
            c=abs(t[i]-t[j])
            return (c-mn).max(mx-c)
        for i in range(h):
            if pivot==h:
                row=tuple(sum(x)/h for x in zip(*rows))
                b=sum(range_at(i,j) for j in range(h))/h
            else:row=rows[pivot];b=range_at(i,pivot)
            y=sub(rows[i],row)
            v=acb(0,t[i]+a*PI/6).exp()*((-1)**i)
            self.cost+=w*v.real
            self.lin(-w*v.imag,y)
            q=HALF.min(-v.real/2+abs(v.imag)*b/6+v.real.max(ZERO)*b*b/24)
            outer(self.M,-w*q,y)
    def check(self,row,target,shift=arb('0.000001')):
        n=self.n;G=self.g
        for rec in row['w']:
            w,tag,*arg=rec
            assert isinstance(w,int) and w>0
            self.stats[tag]+=1
            if self.winner:
                assert tag not in 'FZ'
                if tag in 'AB':assert arg[2]==100
            if tag in 'ABFQ':
                e=G.pair(*arg[:2]);self.total[e]+=w
            w=arb(w)/self.den
            if tag in 'AB':
                assert isinstance(arg[2],int) and arg[2]>=0
                arg[2]=arb(arg[2])/100
            if tag=='A':self.arc(*arg,w)
            elif tag=='B':self.cross(*arg,w)
            elif tag=='F':assert len(arg)==2
            elif tag=='Q':self.smooth(*arg,w)
            elif tag=='Z':self.displaced(*arg,w)
            elif tag=='C':self.closure(*arg,w)
            elif tag=='T':self.transfer(*arg,w)
            else:raise ValueError(tag)
        assert all(self.total[e]==self.den for e in G.pairs)
        # Any extra cost terms represent contacts, with log length zero.
        for K,w in self.W.items():
            if K in self.fixed:continue
            assert w>0,(K,w,self.g.c)
            outer(self.M,w*lower_bound(self.s[K],self.cap[K]),self.vec[K])
        if G.h==3:
            basis=[sub(vec(n,j),vec(n,b[-1])) for b in G.blocks for j in b[:-1]]
        else:basis=[sub(vec(n,j),vec(n,n-1)) for j in range(n-1)]
        # objective normalized as 2*sum log d plus n(n-1)log2 - n log n
        base=n*(n-1)*arb(2).log()-n*arb(n).log()
        if not self.winner:
            test_pd(self.M,basis,self.grad,(target-base)/2-self.cost,shift=shift)
            return
        assert self.mu>target
        if n==10:
            assert abs(self.mu-arb("0.22474582660431496137862648323404"))<arb("3e-32")
            assert abs(self.mu.exp()*10**10-arb("12520044495.237696740862134541194"))<arb("1e-20")
        if n==12:
            assert abs(self.mu-arb("0.25474947068830149339742550562512"))<arb("3e-32")
            assert abs(self.mu.exp()*12**12-arb("11503003235816.02418513926623249961"))<arb("1e-18")
        if n==14:
            assert abs(self.mu-arb("0.23589097319761237642144226186948"))<arb("3e-32")
            assert abs(self.mu.exp()*14**14-arb("14068203682041483.1114060247209934"))<arb("2e-16")
        assert abs(2*self.cost+base-self.mu)<arb("1.e-24")
        # On closure, the linear part agrees with the stationary derivative,
        # hence lies in the span of the two differentiated constraints.
        # Bound the size of an exact correction annihilating it.
        v=[-acb(0,1)*acb(0,self.t[j]).exp()*G.A[j] for j in G.J[1:3]]
        i,j=G.J[1:3]
        H=arb_mat([[a.real,-a.imag] for a in v])
        u=H.solve(arb_mat([[self.grad[k-1]-self.grad[k]] for k in [i,j]]))
        beta=(u[0,0]**2+u[1,0]**2).sqrt().abs_upper()
        if G.h==3:
            # Every block sum is pi/3 throughout the chamber. The two
            # constraint gradients vanish exactly on this smaller basis.
            assert all(sum(v[:k])==0 for v in basis for k in G.J)
            beta=ZERO
        else:
            assert beta<arb('0.000001'),beta
            for k in G.J:
                outer(self.M,-beta/2,[int(j<k) for j in range(n)])
        test_pd(self.M,basis,shift=shift)
        print("winning mu",self.mu)
        print("winning t",self.t)
        print("correction bound",beta)

def verify(path,winning=(1,1,2,1,1,2,2),target=arb(22469)/100000):
    path=Path(path)
    data=json.loads(path.read_text(encoding='utf8'))
    n=sum(winning)
    assert sorted(tuple(r['c']) for r in data)==sorted(words(n))
    assert winning in list(words(n))
    print("sha256",hashlib.sha256(path.read_bytes()).hexdigest())
    print("n",n,"graphs",len(data),"precision",ctx.prec)
    stats={tag:0 for tag in 'ABCTFZQ'}
    for row in data:
        c=tuple(row['c'])
        B=Bound(row,c==winning)
        B.check(row,target)
        for tag in stats:stats[tag]+=B.stats[tag]
        print(''.join(format(i,'x') for i in c),"ok",sum(B.stats.values()),flush=True)
    print('counts',stats)
    print("PASS all graph bounds, stationary enclosure and strict uniqueness")
if __name__=='__main__':
    path=sys.argv[1] if len(sys.argv)>1 else 'sine10.json'
    n=sum(json.loads(Path(path).read_text(encoding="utf8"))[0]['c'])
    if n==10:verify(path)
    elif n==12:verify(path,(1,1,2)*3,arb(25473)/100000)
    elif n==14:verify(path,(1,1,1,1,2,1,1,2,1,1,2),arb(23588)/100000)
    else:raise ValueError(n)
