# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Integer upper bounds for all prices, with exact cell endpoints."""
from bridge_integer import U,PH,PL,price,ceil,trig
from functools import lru_cache

# x in [0,1/4]. Upper sinc from the upper alternating Taylor polynomial through degree four.
def sinc2(i,j):
    assert 0<=4*i<=j
    z=PL*i//j
    t=ceil(z*z)
    a=U-(z*z//(6*U))+ceil(t*t,120*U)
    return ceil(a*a)

@lru_cache(None)
def extra(i,j):
    t=trig(i,j)[0]+4
    return ceil(151*t*(2*U+t),300*U)

def upperB(x,X,y,Y,extraB):
    # x/X lower and y/Y upper
    low=(2132*U//10000)-(365*x*U//(1000*X))+ceil(425*x*x*U,1000*X*X)
    return max(low,166*U//1000,ceil(76*y*U,100*Y)+12*U//1000)+extraB

def small_eta(j,i,D,K,Q,extraB,edge):
    assert D%4==0 and (not edge or j==1)
    # t=1/n in [i/D,(i+1)/D]
    t=0
    for k in range(j+1,K+1):
        if 4*i*k>D:break
        b=upperB(i*k,D,(i+1)*k,D,extraB) if 4*(i+1)*k<D else upperB(i*k,D,1,4,extraB)
        p=price(ceil(Q*min((i+1)*(k-j),D//4-i*j),D),Q)
        if edge:
            q=min(ceil((k-1)*(i+1)*PH,D),ceil(PH,4))
            rem=(98*(2*U*U-q*q))//(200*PH*(k-1))
            p=max(0,p-rem)
        t+=ceil(j*j*(k-j)**2*sinc2(i*(k-j),D)*b*p,k**3*(k*k-1)*U**2)
    if 4*i*(K+1)<=D:
        # replace sum_{k>K} k^-3 by the integral from K up to D/(4i)
        b=2132*U//10000+extraB
        p=price(Q//4,Q)
        t+=ceil(j*j*(D*D-(4*i*K)**2)*b*p,2*D*D*(K*K-1)*U)
    charge=ceil(98*U*(32*D-100*i),10000*D) if edge else 0
    return charge+extra((i+1)*j,D)+ceil(PH**4*sinc2(i*j,D)*t,U**5)

def adaptive(check,initial,maxdepth):
    stack=[(0,initial,0)]
    cells=[]
    while stack:
        i,D,depth=stack.pop()
        cost,ub=check(i,D)
        if cost<ub:
            cells.append((i,D,cost))
        else:
            if depth>=maxdepth:raise ArithmeticError((i,D,cost/U,ub/U))
            stack.extend(((2*i,2*D,depth+1),(2*i+1,2*D,depth+1)))
    return cells
def small(N,extraB,K,Q):
    caps=[]
    for a in range(0,16):
        j=max(a,1)
        lo=lambda i,D:(small_eta(j,i,D,K,Q,extraB,a==0),67*U//100 if a==0 else U)
        cells=adaptive(lo,N,14)
        caps.append((len(cells),max(v for _,_,v in cells)/U))
    print('small slots N K Q',N,K,Q,'leaf counts and worst certified costs')
    print(caps,'total',sum(x[0]for x in caps))

def moments(R):
    # F(u)=u²/2-2u³/3+u⁴/4
    def F(i):
        return 6*R*R*i*i-8*R*i**3+3*i**4
    return [F(i+1)-F(i)for i in range(R)]
def large_eta(i,D,R,mass,Q,extraB):
    slot=32
    # x=j/n in [i/D,(i+1)/D]. u in [h/R,(h+1)/R].
    t=0
    for h,F in enumerate(mass):
        # upper and lower for v=k/j, where |v-1/u|<=1/slot
        m=slot*(h+1)
        l=max(m,slot*R-(h+1))
        H=slot*h
        b=slot*R+h
        if 4*i*l>D*m:continue
        t0=i*l
        t1=D*m
        if 4*(i+1)*b>=D*H:
            B=upperB(t0,t1,1,4,extraB)
        else:
            B=upperB(t0,t1,(i+1)*b,D*H,extraB)
        sinc=sinc2(i*(l-m),D*m)
        idx=ceil(Q*(D-4*i),4*D)
        if h:
            idx=min(idx,ceil(Q*(i+1)*(b-H),D*H))
        p=price(idx,Q)
        t+=F*B*sinc*p
    # beta = (1-1/17²)^(-2)
    return extra(i+1,D)+ceil(t*PH**4*sinc2(i,D)*289**2,U**7*12*R**4*288**2)
def large(R,Q,extraB):
    mass=moments(R)
    def check(i,D):
        return large_eta(i,D,R,mass,Q,extraB),U
    cells=adaptive(check,4,14)
    print('large slots R Q extraB',R,Q,extraB/U,'leaf count',len(cells),'largest denominator',max(d for i,d,v in cells),'max cost',max(v for i,d,v in cells)/U)
    return cells
if __name__=='__main__':
    extraB=46*U//10000
    small(128,extraB,128,2048)
    large(192,2048,extraB)
