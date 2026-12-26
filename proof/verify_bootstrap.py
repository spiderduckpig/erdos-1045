# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Continuous interval checks for the two angular steps after the prefix estimate."""
from flint import arb,ctx
ctx.prec=120
P=arb.pi()
N=128
def a(x):return arb(str(x))
def M(u,v):
    return ((u+v)+abs(u-v))/2
def cap(k,B,R,U,E,steps=1000,top=None):
    # t=k/n, x=1/sqrt(k); all k >= given k
    U=a(U);E=a(E)/N;R=a(R)
    b=a(B)
    v=b.sin();z=(2*b).cos()
    assert b<P/2
    # normalized variance upper using sinc(t), sinc(2t) exact unscaled
    for j in range(steps):
        if top and j*N>top*2*steps:break
        l=arb(j)/(2*steps);h=arb(j+1)/(2*steps)
        t=l.union(h)
        def sinc(q):return (P*q).sinc()
        w=sinc(l).union(sinc(h))*arb(1).union(a(1.0002))
        v2=sinc(2*l).union(sinc(2*h))*arb(1).union(a(1.0005))
        inv=1/a(k).sqrt()
        if j and N*j>2*steps*k:inv=1/(N*l).sqrt()
        # upper bound for the centered variance with 0<=f<=inv via convexity
        def var(f):
            e=R*f*(1-2*t)/2
            return (1-t)*(a(.5)+e*e)-z*(1-2*t)*v2/2-2*v*e*(1-2*t)*w-t*w*w*v*v
        V=max(var(1/a(top).sqrt() if top else arb(0)).upper(),var(inv).upper())
        # terms outside the variance monotone after taking positive upper bounds
        L=(P*t-b).sin()+R*inv*(1-2*t)/2
        G=max(((1-t)*L).upper(),t.upper())+t*w*v
        lhs=inv*(E/R+R*a(.5002)*(1-t)+(2*U*V).sqrt())+U*inv*inv*G
        assert lhs<w*v, (k,B,j,lhs,w*v)
def wtest(B,w,tax):
    K=a(1.145);L=a(.455);w=a(w);d=1-a(tax)/2-L
    h=1-a(B).cos()
    A=(K+L)*(2-h);b=2*(1+L-w)
    if w>=L+1:return
    assert 4*d*(A-b)>h*b*b,(B,w,tax)
def check_caps():
    for b,v in [(2.251,.87),(1.8,.40)]:
        t=a(b)*(P/N).cos()
        assert t-1-t.log()>a(v)/2
    for r,tax in [(2.26,.25),(1.8,.60)]:
        assert 3*(2-a(tax))>2*a(.455)*(1+2*a(r))
    for r,u in [(2.26,.87),(1.8,.40)]:
        for k in (3,5):
            v=a(.25) if k==5 else 4/a(128)
            assert 1+(2*a(u)/k).sqrt()+a(u)/k<a(r)*(v*P).sinc()
    for k,b,w in [(3,.8,.47),(4,.55,.24),(5,.46,.16),(6,.4,.1),(7,.375,.08),(8,.35,.05),(9,.33,.03),(13,.28,0)]:
        cap(k,b,.44,.87,12.25,top=(k if k<9 else 12 if k==9 else None))
        wtest(b,w,.25)
    for k,b,w in [(2,.41,.21),(3,.30,.07),(4,.26,.03),(5,.23,0)]:
        cap(k,b,.245,.4,3.8,top=(k if k<5 else None))
        wtest(b,w,.6)
    print("angular and scalar gates passed",flush=True)
def spectral():
    # h=2 directly by interval. bplus and bminus in the full energy.
    K=a(1.145);L=a(.455)
    for i in range(128):
        x=a(i).union(arb(i+1))/(128*128)
        # x=1/n. sinc normalized
        u=1+2*(2*P*x).cos()
        g=(1-3*x)/u
        p=3*(1-3*x)/u**2
        q=1-x
        Y=(p+q-2*g)/4
        W=Y+g-2*x
        Z=(p-q)/4
        A=(1-1/u)/2
        B=-(1+1/u)/2
        c=K*Y-L*W-A**2/2
        d=K*W-L*Y-B**2/2-a(.35)
        f=(K-L)*Z-A*B/2
        assert c<0 and d<0 and c*d>f**2,(c,d,f)
    # h>=3. upper bounds theta and 2/(ng)
    for lo,hi,j in [(3,3,a(1.455)),(4,7,a(1.34)),(8,16,a(1.34)),(17,0,a(1.34))]:
        tau=arb(128)/(2*(lo-1)*(127-lo))
        if hi:
            z=2*(hi+1)/(a(127-hi)*a(.9997))
        else:
            z=8/(P**2*a(.9997)*(1-128/(a(lo)*(128-lo))))
        u=L*(1-z)-(K-L)*tau
        assert u>0
        assert K+(K-L)*tau+((K-L)*tau)**2/u<j,(lo,u)
    assert a(1.455)*128/(4*126)<a(.37)
    assert a(1.34)*128/(5*125)<a(.37)
    # J_1<=.345 J_2<=.35 J_3<=.37 rest <=1.34/(h+1)+1.34/(n-h+1)
    H4=arb(25)/12
    H42=arb(205)/144
    h=a(128).log()+a(.586)-H4
    assert sum(1/a(i) for i in range(1,65))-a(64).log()<a(.586)
    assert 2*(a(.345)+a(.35)+a(.37)+a(1.34)*h)<a(11.4)
    assert 2*(a(.345)**2+a(.35)**2+a(.37)**2)+a(1.34)**2*(2*(P**2/6-H42)+4*h/128)<a(1.76)
    print("spectral gates passed",flush=True)
if __name__=="__main__":
    check_caps()
    spectral()

def transfer(w):
    L=len(w)
    x=P/128
    T=[arb(0)]*L
    E=w[:]
    for j in range(L-1,1,-1):
        for h in (j//2,(j+1)//2):
            y=x*(j-h)
            # upper radius for the no-compensation price M_{j-h}
            q=arb(0)
            for l in range(1,200):
                b=arb(l)/100
                if b>y.tan() and b*(1+1/(b*y.tan())).log()>P/2-y:
                    q=b*y.sin();break
            assert q>0
            s=E[j]*(x*h).sin()/(x*j).sin()
            # bound the linear propagation coefficient by this same upper ratio
            T[h]+=s*q
            E[h]+=s
    return T
def numbers():
    r=[0,1,1.455,.47,.24,.16,.10,.08,.05,.03,.03,.03,.03]
    f=[0,1,.21,.07,.03]
    for w in [r,f]:
        T=transfer(list(map(a,w)))
        print("angular charges",float(sum(map(a,w))),[round(float(x),6) for x in T])
        assert max(T[2:])<(a(.12) if w==r else a(.005))
        assert T[1]<(a(.06) if w==r else a(.01))
    for i,(D,U,lam) in enumerate([(11,.87,.662),(2.5,.4,.533),(1.,.24,.495),(.8,.20,.485)]):
        B=a(.37)+a(U)*a(11.4)/128+(2*a(U)*a(1.76)/128).sqrt()+sum(map(a,(f if i else r)))/64+a(D)/(2*128**2)
        assert B<a(lam),(i,B,lam)
        c=a(.992)-a(lam)
        m=a(1.235)*a(lam)-a(.224)
        if i<3:
            d,u=[(2.5,.4),(1.,.24),(.8,.20)][i]
            assert m<c*a(d) and m<(a(1.88) if i==0 else a(1.98))*a(u),(i,c,m)
        else:
            assert c>a(.506) and m<a(.375)
    t=transfer([arb(0)]+[1/a(i)**2 for i in range(1,25)])
    print("weighted cutoff charges",float(max(t)))
    assert max(t)<a(.0065)
if __name__=='__main__':numbers()

def cuts():
    cap(2,.27,.177,.20,2.0)
    for r in (a(.492),a(1.8)):assert r-1-r.log()>a(.20)
    assert a(.492)-a(1.985)/256-(P/128).tan()*(a(.652)/2).sqrt()>a(.4702)
    # linear coefficients
    for special in (True,False):
        j=100
        yy=sum((1/a(l+1)+2/a(128))/l**2 for l in range(2,j+1) if not special or l%2)
        yy+=a(.5)/j**2+2/(128*a(j))
        lx=16*yy/P**2+(16*(1+a(128).log())/128**2 if special else 0)
        if special:
            ly=2/P**2*(P**2/6-1)+2/a(128)
        else:
            ly=8/P**2*(P**2/6-a(1.25))+a(2.4)/128
        assert lx<(a(.081) if special else a(.27))
        assert ly<(a(.15) if special else a(.36))
        largest=arb(0)
        for i in range(75):
            D=arb(i+1)/100
            H=a(1.235)+D
            for j in range(20):
                U=arb(j)/100
                if 506*i+1380*j>=37500:continue
                T=(a(.375)-a(.506)*i/100-a(1.38)*U)/a(.59)
                Z=a(.485)*H+a(1.41)*T-a(1.38)*U
                R=a(2.8)*T
                V=((a(3.1)*T).sqrt()+a(.19)*Z.sqrt())**2
                Bx=(lx*V).sqrt()
                w=U+a(.01)
                By=(2*H*ly*(1+w+(2*w).sqrt())).sqrt()
                c2=(2*(a(1.645)*H/128+a(.0065)*T)+Z/625)/a(.47)
                err=2/P*(a(4.65)*R*c2).sqrt()
                rem=(4*(R+Z/a(.47))+H)/128
                tot=Bx+By+err+rem
                assert tot<(a(1.9) if special else a(2.7)),(special,i,j,tot)
                largest=max(largest,tot)
        print("cut gate",special,float(lx),float(ly),float(largest))
if __name__=="__main__":cuts()

def trial():
    for n in range(16,128,2):
        x=P/n
        A=n*(x/2).tan()
        b=(n//2+1)//3
        ll=(b,n//2-2*b,b)
        def cf(p):
            return (2*A/n/(p*x).sin())**2*(3-2*sum((2*p*t*x).cos() for t in ll))
        V=sum((l-1)*(n-l-1)*x.sin()**2/n/((l-1)*x).sin()/((l+1)*x).sin()*cf(l) for l in range(3,n-2,2))/2
        assert 4*cf(1)<a(.25)
        r=(A+a(.5))/n
        D=(2*x.sin()/n)/12
        assert V*(1-D/A)**2-r*r*A*A/(4*(1-r*r))>a(.224)
    print("balanced trials passed")
if __name__=="__main__":trial()
