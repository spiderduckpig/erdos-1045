# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
from finite_box import *
def finite_near(n,L):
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
    cutoff=4*A0*lo(K[0])/n-L/(4*n*A0)
    C0={l:2*l*A0/(n*hi(S[l])) for l in (1,3)}
    C1={l:2*l*A1/(n*lo(S[l])) for l in (3,5,7)}
    r=max((v-cutoff)/t for v,t in J)/C0[3]
    assert 0<r<1
    # Discard harmless denominator digits before powers and square roots.
    r=F((r*10**10).__ceil__(),10**10)
    d=1-r
    threshold=lo(V)-F(L,n*n)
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
    return lo(V),margin,lo(near[-1]),-hi(far[-1]),gap0,13-gap1



if __name__=='__main__':
    pi_check()
    row=[(F(20),0)]*6
    for n in range(128,4096,2):
        out=finite_near(n,27)
        assert out[0]>F(258,1000) and out[4]>F(121,10)
        row=[min(x,(v,n))for x,v in zip(row,out)]
    assert sum(F(1,j*j*(3*j+1))for j in range(1,18,2))-F(1234,1000*4096)-F(54,4096**2)>F(2652,10000)
    print('threshold 27, even 128 through 4094, minima and locations')
    print([(float(x),n) for x,n in row])
