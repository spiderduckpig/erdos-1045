# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Exhaustive certificates via sign improvement. No numerical decisions about coverage."""
from near_improve import finite_near
from finite_box import inputs,pi_check,Q
from secant_filter import cutoff
from secant_inputs import balanced

def bits(x,m):
    y=[1-2*((x>>i)&1)for i in range(m)]
    return y+[-v for v in y]
def half(s):
    return sum(int(v<0)<<j for j,v in enumerate(s[:len(s)//2]))
def canon(x,m):
    mask=(1<<m)-1
    y=x|((mask^x)<<m)|(x<<(2*m))
    r=int(format(x,'0%db'%m)[::-1],2)
    z=r|((mask^r)<<m)|(r<<(2*m))
    return min((v>>i)&mask for i in range(2*m)for v in (y,z))
def classes(m):
    mask=(1<<m)-1
    for x in range(1<<(m-1)):
        y=x|((mask^x)<<m)|(x<<(2*m))
        for i in range(1,2*m):
            if (y>>i)&mask<x:break
        else:
            if x==canon(x,m):yield x

def domain(n,brute=False):
    L=cutoff(n)
    C,S,A,G,K,B=inputs(n)
    m=n//2;mask=(1<<m)-1
    best=canon(half(balanced(n)),m)
    def value(x):
        y=x|((mask^x)<<m)|(x<<(2*m))
        t=sum(p*(m-2*(((y>>j)^x)&mask).bit_count()) for j,p in enumerate(K))
        return 4*A*A*t//(Q*Q*n*n)
    assert abs(value(best)-B)*10**14<Q
    def ok(x):
        return L is None or (B-value(x))*n*n*10**7<=(L*10**7+1)*Q
    if n<=40 or brute:
        seen={x for x in classes(m) if ok(x)}
        assert best in seen
    else:
        finite_near(n,L)
        todo=[best];seen={best};bad=set()
        toggles=[1<<j for j in range(m)]
        toggles.extend((1<<j)|(1<<((j+k)%m))for j in range(m)for k in range(1,(n-1)//24+1))
        while todo:
            x=todo.pop()
            for t in toggles:
                y=canon(x^t,m)
                if y in seen or y in bad:continue
                if ok(y):
                    seen.add(y);todo.append(y)
                else:bad.add(y)
    return [best]+sorted(seen-{best},key=lambda x:(-value(x),x))
if __name__=='__main__':
    pi_check()
    total=0
    for n in range(16,128,2):
        d=domain(n)
        total+=len(d)
        print(n,len(d),*d[:3],flush=True)
    print('total',total)
