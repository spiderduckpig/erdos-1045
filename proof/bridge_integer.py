# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Proof of the spectral bounds and all finite checks in BRIDGE. Integer scales throughout."""
from math import factorial
from fractions import Fraction as F
from functools import lru_cache

assert __debug__
U=10**24
W=10**54
def ceil(a,b=U):
    return -((-a)//b)

def machin():
    def arctan(q):
        s=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(48)),F())
        return s,s+F(1,97*q**97)
    a,b=arctan(5)
    c,d=arctan(239)
    lo,hi=16*a-4*d,16*b-4*c
    assert (lo*W)//1==(hi*W)//1
    return (lo*W)//1
PI=machin()
PL=PI*U//W
PH=PL+1
assert PL==3141592653589793238462643

def trig(k,n):
    """Lower numerators on scale U, add 4 for upper, 0<=k/n<=1/2."""
    assert 0<=2*k<=n
    x=k*PI//n
    xx=x*x
    d=W*W
    s,a=x,x
    c,b=W,W
    for j in range(2,35,2):
        a=(-a*xx)//(d*j*(j+1))
        b=(-b*xx)//(d*j*(j-1))
        s+=a
        c+=b
    return max(0,s*U//W-2),max(0,c*U//W-2)

# Through order 34, x<1.571. First omitted terms <10^-30.
# Recurrence term error is <= 4/W, total angle and summation error <100/W.
assert F(1571,1000)**36/factorial(36) < F(1,10**30)

@lru_cache(None)
def price(k,n):
    """Uniform upper price for arguments <= k/n by an exact upper on exp."""
    assert 0<4*k<=n
    scale=10**7
    s,c=trig(k,n)
    def valid(B):
        if B*c<=(s+4)*scale:return False
        # exp(X) <= (1-X/2^48)^(-2^48), X=(pi/2-k*pi/n)/b.
        x=ceil((PI+1)*(n-2*k)*scale,2*n*B)
        if x>=16*W:return False
        y=ceil(W*W,W-ceil(x,2**48))
        for _ in range(48):y=ceil(y*y,W)
        return (y-W)*(s+4)*B<W*c*scale
    lo,hi=0,2*scale
    while hi-lo>1:
        mid=(hi+lo)//2
        if valid(mid):hi=mid
        else:lo=mid
    assert valid(hi)
    return hi*(U//scale)

def finite(n):
    r,m=n//4,n//2
    T=[trig(k,n) for k in range(m+1)]
    s=[a for a,b in T]
    h=[x+4 for x in s]
    C=[b+4 for a,b in T]
    ex={4:[50],8:[158,21],12:[141,167,17],16:[128,189,182,0],20:[112,183,200,175,0]}
    if n in ex:
        cs=[x*(U//100) for x in ex[n]]
    elif n%4==0:
        cs=[(131 if n<=40 else 143)*(U//100)]*r
    elif n%4==3:
        cs=[3*U//2+ceil(13*U,2*n)]*r
    else:
        cs=[3*U//2]*r
    cs=[0]+cs
    Wt=ceil(2*sum(U+ceil(cs[j]*h[j]**2,U**2) for j in range(1,r+1)),n)
    b=[0]*(r+1)
    sc=[h[j]*C[j] for j in range(r+1)]
    sp=[0]+[h[j]**2*price(ceil(2048*j,n),2048) for j in range(1,r)]
    maxeta=0
    for j in range(r,0,-1):
        cost=ceil(h[j]**2*sum(t*p for t,p in zip(b[j+1:],sp[1:])),U**5)
        eta=cost+ceil(cs[j]*h[j]*(2*U+h[j]),3*U**2)
        maxeta=max(maxeta,eta)
        assert eta<U,(n,j,eta)
        if j>1:
            R=U+ceil(cs[j]*h[j]**2,U**2)+ceil(h[j]**2*sum(t*p for t,p in zip(b[j+1:],sc[1:])),U**4)
            Z=sum(s[k]*s[j-k] for k in range(1,j))
            b[j]=ceil(2*R*U**3,s[j]*Z)
    def sinl(k):
        k%=n
        return s[min(k,n-k)]
    H1=U-Wt-ceil(U,n)
    assert H1>0
    gap=U
    for l in range(2,m+1):
        prefix=2*sum((cs[j]-1)*sinl(l*j)**2 for j in range(1,r+1) if cs[j])//(U**2)
        tail=sum((1 if 2*j==n else 2)*ceil(U*(sinl(l*j)+4)**2,s[j]**2) for j in range(r+1,m+1))
        rhs=H1*sinl(m*l)**2//h[m]**2
        gap=min(gap,rhs-ceil(tail-prefix,n))
    assert gap>0,(n,gap)
    return maxeta,H1,gap


def support():
    p0,p1=F(PL,U),F(PH,U)
    a=p1*23/128
    assert a<F('.565')
    assert p1/(3*(1-a*a/6))<F('1.12')
    assert p1*a/(16*(1-a*a/8))<F('.12')
    assert (1-a*a/8)**2>F('.91')
    assert F('9.02')/96<F('.099')
    for rem in range(4):
        e=1-F(rem,2)
        c=F('1.51') if rem==3 else F('1.50')
        s,b=trig(127 if rem==3 else 128,512)
        mean=-c*(F(1,2)+min(F(),e-2*(rem==0))/128)+2*(b+4)/(p0*s)
        assert mean<F('-.099')
        A=-e*(2+c)+2*c*(rem==0)
        sign=[0,1,0,-1]
        def J(l,pi):
            return F(l,2)-c/4-2/pi*sum(F((l-h)*sign[h%4],h) for h in range(1,l))+c*sign[l%4]/(2*pi*l)
        caps=[]
        for l in range(1,24):
            C=A*F(1-[1,0,-1,0][l%4],2)
            err=F('1.12')*l*l/128**2
            lo,hi=sorted((J(l,p0),J(l,p1)))
            if l==1:
                assert lo+min(F(),C)/128-err>F('.35')
                assert 1-lo+max(F(),-1-C)/128+err<F('.64')
            else:
                cap=hi+max(F(),C)/128+err
                assert cap<(F('.06') if l%2 else 0)
                caps.append((cap,l))
        even=max((v,l)for v,l in caps if l%2==0)
        print('residue',rem,'largest even-frequency bound',float(even[0]),'at',even[1])

if __name__=='__main__':
    rows=[(finite(n),n) for n in range(4,128)]
    for j,(name,fn) in enumerate([('eta',max),('H1',min),('gap',min)]):
        x,n=fn((v[j],n)for v,n in rows)
        print('finite',name,x/U,'at',n)
    support()
