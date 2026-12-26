# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""The degree of the exact twelve-point value. No search data imported."""
from flint import fmpz_poly as poly,nmod_poly,ctx
ctx.threads=1
if not __debug__:raise RuntimeError("assertions required")

class E:
    """Polynomials with coefficients a+b*sqrt(3)."""
    def __init__(self,a,b=0):
        if isinstance(a,E):self.a,self.b=a.a,a.b
        else:self.a,self.b=poly(a),poly(b)
    def __add__(u,v):
        v=E(v);return E(u.a+v.a,u.b+v.b)
    __radd__=__add__
    def __neg__(u):return E(-u.a,-u.b)
    def __sub__(u,v):return u+-v
    def __rsub__(u,v):return -u+v
    def __mul__(u,v):
        v=E(v);return E(u.a*v.a+3*u.b*v.b,u.a*v.b+u.b*v.a)
    __rmul__=__mul__
    def norm(u):return u.a**2-3*u.b**2
    def __truediv__(u,v):
        v=E(v);w=u*E(v.a,-v.b)
        return E(w.a/v.norm(),w.b/v.norm())
    def __pow__(u,k):
        assert k>=0
        v=E(1)
        for i in range(k):v=v*u
        return v
    def diff(u):return E(u.a.derivative(),u.b.derivative())
    def deg(u):return max(u.a.degree(),u.b.degree())
    def sign(u,k):
        a,b=u.a[k],u.b[k]
        assert a or b
        v=a if a*a>3*b*b else b
        return 1 if v>0 else -1

z=E([0,1]);s=E(0,1)
D=24*(1+z*z)
r=8*s*(1-3*z*z)
h=r/2-48*z
t=D**2/8-3*h**2/2
d=3*h*D**2/4-h**3
U=2*t*r*(D-r)*(D**2/4+h**2)*(r**3+(D-r)**3)
U*=((t*D)**2+(d-r**3)**2)*((t*D)**2+(d+(D-r)**3)**2)
# U / D^21 is the bracket in the product.
U=U/(1+z*z)**6
W=U.diff()*(1+z*z)-30*z*U
P=W/(z**2*(z-2+s)**2)
assert P.deg()==26
S=sum(E(P.a[k],P.b[k])*((2-s)*z)**k*(1+z)**(26-k) for k in range(27))
signs=[S.sign(k) for k in range(27)]
assert sum(a!=b for a,b in zip(signs,signs[1:]))==1
print("Descartes increasing",signs)
N=P.norm()
assert N.degree()==52
def mod(p):
    def fp(a):return nmod_poly([int(x) for x in a],p)
    f=fp(N)
    if f.degree()!=52:return
    f=f/f.leading_coefficient()
    x=nmod_poly([0,1],p)
    xp=lambda a,k:a.pow_mod(p**k,f)
    if xp(x,52)!=x:return
    for i in (26,4):
        if not f.gcd(xp(x,i)-x).is_one():return
    print("irreducible at",p)
    def inv(a):
        g,v,_=a.xgcd(f)
        assert g.is_one()
        return v
    u=-(fp(P.a)*inv(fp(P.b)))%f
    assert (u*u-3)%f==0
    L=((fp(U.a)+fp(U.b)*u)*inv((1+x*x).pow_mod(15,f)*pow(24,21,p)))%f
    M=L.pow_mod(6,f)*pow(2**132*3**12,1,p)%f
    assert xp(M,52)==M
    print("value excludes subfields",[(i,xp(M,i)!=M) for i in (26,4)])
    if xp(M,26)==M or xp(M,4)==M:return
    print("M modulo N modulo p",M)
    return True
assert mod(43)
print("PASS degree of value 52")
