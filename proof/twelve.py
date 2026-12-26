# /// script
# requires-python = ">=3.13"
# dependencies = ["sympy"]
# ///
import sympy as s
z=s.symbols("z")
r=s.sqrt(3)
R=(1-3*z**2)/(r*(1+z**2))
H=R/2-2*z/(1+z**2)
T=s.Rational(1,8)-3*H**2/2
D=3*H/4-H**3
fac=lambda v:s.factor(s.cancel(v),extension=r)
L=[2*T,R,1-R,H**2+s.Rational(1,4),R**3+(1-R)**3,T**2+(D-R**3)**2,T**2+(D+(1-R)**3)**2]
U=s.S(1)
for x in L:
    q=fac(x);print(q)
    U=s.cancel(U*q)
print("U",fac(U))
f=fac(U.diff(z))

n,d=s.fraction(f)
P=s.Poly(n,z,extension=r).exquo(s.Poly(z**2*(z-2+r)**2,z,extension=r)).monic()
print('P degree',P.degree())
N=s.Poly(P.as_expr()*P.as_expr().xreplace({r:-r}),z,domain=s.QQ).primitive()[1]
print('norm',N.degree(), [q.degree() for q,k in N.factor_list()[1]])

x=z/(2-r-z)
y=s.symbols("y")
M=s.Poly(0,y,extension=r)
for i,j in enumerate(P.all_coeffs()):M+=s.Poly(j*((2-r)*y)**(26-i)*(1+y)**i,y,extension=r)
sign=lambda a:1 if a>0 else -1 if a<0 else 0
print("Descartes",list(map(sign,M.all_coeffs())))
for m in [131,132,133]:
    print(m,sign(P.eval(s.Rational(m,1000))))
v=s.Float("0.26184052483510112172140341069118186",40)
t=s.tan(v/2)
print("z",t)
P=2**132*3**12*U**6
print("M",s.N(P.subs(z,t),34))
print("mu",s.N(s.log(P.subs(z,t)/12**12),34))
