# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Integer certificate for BOX.md. No files, no dependencies, one thread."""
from fractions import Fraction as F
from math import isqrt, factorial
import sys

Q = 10**52
P = 31415926535897932384626433832795028841971693993751058
R = 10**14
def lo(a):
    return F((a*R)//Q-1,R)
def hi(a):
    return F((a*R)//Q+2,R)
def sqrt_up(h):
    return F(isqrt(h.numerator*R**2//h.denominator)+1,R)
def pi_check():
    def at(k):
        return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(51))
    t=16*at(5)-4*at(239)
    assert P<Q*(t-F(20,5**103)) and Q*(t+F(20,5**103))<P+1
    assert F(53,100)**48*Q<factorial(48)
    assert F(314159,10**5)*Q<P<P+1<F(314160,10**5)*Q

def trig(n):
    z=P//n
    c,u,s=Q,Q,0
    for k in range(1,48):
        u=u*z//(Q*k)
        if k%2:s+=u*(-1)**(k//2)
        else:c+=u*(-1)**(k//2)
    a,b=Q,0
    C,S=[],[]
    for _ in range(n):
        C.append(a);S.append(b)
        a,b=(a*c-b*s)//Q,(a*s+b*c)//Q
    C.extend([-x for x in C])
    S.extend([-x for x in S])
    return C,S

def inputs(n):
    C,S=trig(n)
    m=n//2;h=(m+1)//3
    k0=k1=V=0
    G={}
    A=n*S[1]*Q//(Q+C[1])
    for j in range(3,m+1,2):
        w=1 if j==m else 2
        g=(Q*(j-1)*(n-j-1)*S[1]**2)//(n*S[j-1]*S[j+1])
        if j<=9:G[j]=g
        k0+=w*g
        k1+=w*(g*C[2*j]//Q)
        b=3*Q-4*C[2*(h*j%n)]-2*C[2*((m-2*h)*j%n)]
        V+=w*(4*g*A*A*b//(Q*n*n*S[j]**2))
    K=[k0//2,k1//2]
    for j in range(1,m-1):
        K.append(2*C[2]*K[j]//Q-K[j-1]+2*S[1]**2*C[2*j]//S[2*j]**2)
    return C,S,A,G,K,V//2

def small(n):
    C,S,A,G,K,V=inputs(n)
    m=n//2
    ranks={}
    for k in range(1<<(m-1)):
        v=[1-2*((k>>j)&1) for j in range(m)]
        y=v+[-a for a in v]
        js=[j for j in range(n) if y[j]!=y[j-1]]
        h=len(js)//2
        jumps=tuple(j-i for i,j in zip(js[:h],js[1:h+1]))
        idx=min(t[b:]+t[:b] for t in (jumps,jumps[::-1]) for b in range(h))
        t=sum(K[abs(i-j)]*v[i]*v[j] for i in range(m) for j in range(m))
        a=4*A*A*t//(Q*Q*m*m*4)
        if idx in ranks:
            assert abs(ranks[idx]-a)*R<Q
        ranks[idx]=a
    win=sorted(ranks.items(),key=lambda x:-x[1])
    assert abs(win[0][1]-V)*R<Q
    assert len(win[0][0])==3 and max(win[0][0])-min(win[0][0])<=1
    expect={6:(3,),8:(4,),10:(1,1,1,1,1),12:(1,1,1,1,2),14:(1,1,1,2,2)}
    runner=win[1][0]
    if n<16:assert runner==expect[n]
    else:assert len(runner)==3 and max(runner)-min(runner)==2
    gap=n*n*(lo(V)-hi(win[1][1]))
    assert (F(6,5) if n==10 else 8)<gap<13
    if len(win)>2:
        assert lo(win[1][1])>hi(win[2][1])
        if n>=18:assert (lo(V)-hi(win[2][1]))*n*n>13
    print(n,'classes',len(win),'top',win[0][0],runner,'gap floor 1e-5',int(gap*10**5))

def finite(n):
    C,S,A,G,K,V=inputs(n)
    m=n//2
    h=(m+1)//3
    near=K[:(n+23)//24]
    far=K[n//8+1:(5*n+23)//24]
    assert near and far
    assert all(lo(x)>hi(y) for x,y in zip(near,near[1:]))
    assert all(hi(x)<lo(y) for x,y in zip(far,far[1:]))
    assert lo(near[-1])>0 and hi(far[-1])<-F(83,1000)
    A0,A1=lo(A),hi(A)
    gap0=-32*A0*A0*hi(K[h])
    gap1=-32*A1*A1*lo(K[h])
    assert 8<gap0<gap1<13
    dual=[(50,23,5000),(45,37,5139)] if n<80 else [(100,50,10000),(100,100,13065)]
    J=[]
    for p,q,r in dual:
        tot=sum(abs(p*C[6*i%(2*n)]+q*S[6*i%(2*n)]-200*K[i]) for i in range(m))
        j=A*tot//(100*m*Q)
        J.append((hi(j),F(r,10000)))
    cutoff=4*A0*lo(K[0])/n-13/(4*n*A0)
    C0={l:2*l*A0/(n*hi(S[l])) for l in (1,3)}
    C1={l:2*l*A1/(n*lo(S[l])) for l in (3,5,7)}
    r=max((v-cutoff)/t for v,t in J)/C0[3]
    assert 0<r<1
    # Discard harmless denominator digits before powers and square roots.
    r=F((r*10**10).__ceil__(),10**10)
    d=1-r
    threshold=lo(V)-F(13,n*n)
    def coarse(x):
        return hi(G[5])*A1*A1/2+(hi(G[3])-lo(G[5]))*C1[3]**2*x*x
    if coarse(r)<threshold:
        margin=threshold-coarse(r)
    else:
        assert r>F(21,25)
        H=(hi(G[5])-lo(G[9]))*C1[5]**2+(hi(G[7])-lo(G[9]))*C1[7]**2
        I=lo(G[9])*C0[1]**2
        assert H>0 and (I<=H or 4*H*H*d>F(6,5)*(I-H)**2)
        def fine(t):
            return (hi(G[9])*A1*A1/2+(hi(G[3])-lo(G[9]))*C1[3]**2*(1-t)**2
                    +(H-I)*F(6,5)*t+4*H*t*(sqrt_up(F(6,5)*t)+t))
        margin=threshold-max(coarse(F(21,25)),fine(F(4,25)),fine(d))
    assert margin>0,(n,margin)
    return margin,lo(near[-1]),-hi(far[-1]),gap0,13-gap1

def run(maxn=4094):
    pi_check()
    for n in range(6,min(30,maxn+1),2):small(n)
    print('Finite supports and kernel signs through',maxn,flush=True)
    if maxn<30:return
    bounds=[(F(20),-1)]*5
    count=0
    for n in range(30,maxn+1,2):
        bounds=[min(a,(b,n)) for a,b in zip(bounds,finite(n))]
        count+=1
    print('orders',count,'minima in billionths rounded down and orders')
    print([(int(a*10**9),n) for a,n in bounds])
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 4094)
