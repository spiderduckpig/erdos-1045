# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Outward bounds for the word and chart from n=128. See FROZEN.md."""
from flint import arb,ctx
ctx.prec=144
def a(x):return arb(str(x))
pi=arb.pi()
N=128
J=a(1.571)
d=a(.509)
gamma=a(.251);g2=a(.63);b=a(.85)
ct=a(4.32)
def nums(*x):return [round(float(t),6)for t in x]
def square(A,B,C,P,Q,R):
    # A y²+B z² <= C y z+P y + Q z+R
    det=A*B-(C/2)**2
    assert A>0 and B>0 and det>0
    s0=(B*P+C*Q/2)/(2*det)
    w0=(A*Q+C*P/2)/(2*det)
    V=(s0*P+w0*Q)/2+R
    return s0+(V*B/det).sqrt(),w0+(V*A/det).sqrt(),V
def row(s,w,p,L,K,lmb,mode=0,mq=0,dl=0,verbose=0):
    s,w,p,L,K,lmb,mq,dl=map(a,(s,w,p,L,K,lmb,mq,dl))
    # s,w upper actual S,W; p upper first harmonic rms P.
    rt=(2*d).sqrt()
    T=min(a(.078),ct*s/N)
    D=J+2*s+a(.64)*s*s
    hh=1/T.cos()
    if not mode:
        q=a(2.05);X=a(8.3)
    else:
        q=hh*((J*J+(1+a(.32)*J+a(.64)*s+a(.1024)*s*s)*8*s*s/N).sqrt()+ct*s*(p/N+(b/N).sqrt()*w))
        p=min(q,p)
        p0=a(2).sqrt()*p
        X=D*hh+hh*ct*s*(p0/N+a(.653)*w)+p0
    x=X/N
    r=(a(.64)*s+T+a(.653)*w)/(1-x)
    h=1-(a(.27)+x.asin()).cos()
    sec=(L*(1+2*a(1.8)/(1-x))<3 and 4*(1-L)*((K+L)*(2-h)-2*(1+L))>4*h*(1+L)**2)
    assert sec or (r<1 and 2*r/(3*(1-r))<min(1-L,K-1)),(s,w,q,x,r,h,L,K)
    assert lmb>K and L>0 and K>1 and L<1
    l=(L*lmb/(lmb+L)-lmb*x*x)/(1-x*x)**2
    k=(K*lmb/(lmb-K)+lmb*x*x)/(1-x*x)**2
    assert l>0
    A=l*T.cos()**2-k*T*T-l*T*d.sqrt()-2*k*T*(d/2).sqrt()+min(a(0),(1-a(1)/N)*(1-T*T/12)-(l+k)/2)*d
    B=l-a(.26)*(k-l)
    C=a(0)
    H=q**2/2
    if mq>0:H=min(H,H-(1/gamma-a(1.52))*mq,a(1.52)*gamma*q*q/2+p*p/2)
    F=X*H.sqrt()
    P=2*F/(1-x*x)*(1+a(1.4)*T)
    Q=2*F*x/(1-x*x)*a(1.52).sqrt()
    R=a(.9)+F*F/(2*(1-x*x))
    mq0=a(.256)-square(A,B,C,P,Q,R)[2]/N**2
    pnext=(q*q-2*mq0/gamma).sqrt()
    if verbose:print('base',nums(s,w,q,X,A,B,P,Q,R,mq0,pnext))
    # branch 0 or 1 uses support at q, branch 2 uses signed expansion
    G=g2*(J if mode==2 else q)
    A-=G*(a(1.28)/N+a(.51)*D*2*d/N**2)
    C=G*hh*rt*(b/N).sqrt()
    P+=G*hh*rt*p
    if mode<2:
        P+=a(6.29)*(gamma/2).sqrt()*q
        qd=a(2)
    else:
        assert s<a(.5) and w<a(.3) and T<a(.02)
        c=a(1.58)
        p2=p+T*q
        # ppeak/n in the error
        pk=(a(2).sqrt()*p+T*X)/N+a(.653)*w
        B-=G*c*b/N
        Q+=2*G*c*(b/N).sqrt()*p2
        R+=G*c*p2*p2
        alpha=(1+a(.32)*s)*(a(8)/N).sqrt()+a(.51)*D*rt*T/N+ct*hh*p/N
        beta=(ct*hh*s+c*pk)*(b/N).sqrt()
        c0=c*pk*p2
        A-=gamma/2*alpha**2;B-=gamma/2*beta**2;C+=gamma*alpha*beta
        P+=gamma*alpha*c0;Q+=gamma*beta*c0;R+=gamma/2*c0*c0
        qd=alpha*s+beta*w+c0/N
        if dl>0:
            mf=a(.256)-dl/N**2
            assert 4*mf>gamma*J**2
            Gvar=(2*gamma*mf-(2*mf/J)**2).sqrt()
        else:Gvar=gamma*J/2
        P+=2*(Gvar*2*pi*J).sqrt()
    ns,nw,loss=square(A,B,C,P,Q,R)
    dl0=loss/(1-4*s/pi) if mode==2 else a(999)
    if verbose:print('bound',nums(A,B,C,P,Q,R,ns,nw,dl0,mq0,pnext,qd))
    return ns,nw,dl0,mq0,pnext,qd,q
def check():
    assert pi**2*a(.9997)*a(23)/96>2/b
    assert (2*(pi**2/6-1)/4+2*((a(64).log()+a(.586)-1))/128)<g2*g2
    assert (a(2)*(a(64).log()+1)).sqrt()<a(4.3)
    # Initial row uses M=sqrt(128*n), followed by n in every other row.
    # Check the starting bound on M |X|_infty and Q in (6).
    D=a(.75);U=a(.20);H=a(1.985);t=(a(1.001)*D/N).sqrt()
    DU=a(.375)**2/(4*a(.506)*a(1.97))
    qx=J*(1+a(1.55)*U)+((4*J*J*U+a(1.001)*N*DU)*a(1.55)).sqrt()+H*t/2
    assert qx/t.cos()+a(2).sqrt()*a(2.05)<a(8.3)
    qm=J/t.cos()*(1+4*(1/(pi/(2*N)).cos()-1)+a(9.9)*a(3.1)*U/N).sqrt()
    assert qm+(a(1.001)*a(3.1)*DU).sqrt()/t.cos()+t.tan()*H/a(N).sqrt()<a(2.05)
    assert d>a(128)/252*a(1.0001)
    assert a(.653)**2>b/2
    data=[
      (2.3,3.5,2.05,.60,1.27,12,0),
      (.88,.62,2.05,.59,1.28,12,1),
      (.65,.45,2.0,.60,1.27,12,1),
      (.4,.31,1.8,.61,1.26,16,1),
      (.31,.22,1.7,.62,1.25,16,1),
      (.25,.18,1.65,.69,1.31,20,1),
      (.23,.16,1.61,.74,1.26,24,1),
      (.20,.13,1.60,.78,1.22,24,1),
      (.19,.12,.73,.80,1.2,30,2,.253),
      (.12,.078,.7,.87,1.13,40,2,.254,45),
      (.09,.056,.69,.90,1.1,45,2,.255,28),
      (.08,.05,.23,.92,1.08,55,2,.255,27),
      (.06,.035,.20,.94,1.06,65,2,.255,15)]
    for i,u in enumerate(data):
        ns,nw,loss,mq,p,qd,q=row(*u)
        if i>=8:assert loss<a((39.58,26.81,23.57,12.52,11.15)[i-8])
        print(i,*nums(ns,nw,loss,mq,p,qd,q))
        if i+1==len(data):
            assert loss<a(11.15) and ns<7 and nw<4
            break
        v=data[i+1]
        assert ns<N*a(v[0]) and nw<N*a(v[1])
        if loss<27:p=min(p,25/a(N)+qd)
        if loss<13:p=min(p,15/a(N)+qd)
        assert min(p,q)<=a(v[2])
        if len(v)>7:assert mq>a(v[7])
        if len(v)>8:assert loss<a(v[8])
    print('all rows passed')
if __name__=='__main__':check()
