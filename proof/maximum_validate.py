# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Cross-check the displayed enclosures against the two mathematical proof regimes."""
import re
from pathlib import Path
from flint import arb,ctx
ctx.prec=620
def rows(fn,prec):
    a={}
    for line in Path(fn).read_text(encoding="utf-8-sig").splitlines():
        n,z=line.split(" M ")
        n=int(n)
        P,L=map(arb,z.split(" log(M/n^n) "))
        assert n not in a
        eps=arb(1)/10**prec
        assert P>0 and P.rad()<eps*P and L.rad()<eps
        assert (P/(n**n)).log().overlaps(L)
        if n>=3 and n%2==1:
            q=arb.pi()/(2*n)
            assert L.overlaps(-(n*(n-1))*q.cos().log())
        a[n]=(P,L)
    return a

def main():
    low=rows("maximum.log",32)
    high=rows("hundred.log",100)
    assert sorted(low)==list(range(133))
    assert sorted(high)==[7,8,10,12,14,16,42,122,126,128,130,132,256,300]
    for n in set(low)&set(high):
        assert all(x.overlaps(y)for x,y in zip(low[n],high[n]))
    data=Path("proof-2106.log").read_text(encoding="utf-8-sig")
    small=re.findall(r"winning mu (\[[^]]+\])",data)
    ref=dict(zip(range(6,16,2),map(arb,small)))
    ref.update({int(i):arb(x)for i,x in re.findall(r"^(\d+) (\[0\.2[^]]+\]) \d",data,re.MULTILINE)})
    assert sorted(ref)==list(range(6,128,2))
    for n,v in ref.items():assert low[n][1].overlaps(v)
    for n in range(6,132,2):
        a,b=low[n][1],low[n+2][1]
        assert a>b if n%6==0 else a<b
    print("PASS",len(low),"orders at 32 digits,",len(high),"at 100 digits,",len(ref),"even references.")
if __name__=="__main__":main()
