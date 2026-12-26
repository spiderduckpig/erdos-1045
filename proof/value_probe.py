# /// script
# requires-python = ">=3.13"
# dependencies = ["numpy","scipy","python-flint"]
# ///
"""Independent numerical comparison below 128; certified bounds at and above 128."""
from value_even import arb,ctx,evaluate,check,proposal
import re,sys
from pathlib import Path
ctx.prec=224
def finite():
    data=Path("proof-2106.log").read_text(encoding="utf-8-sig")
    small=re.findall(r"winning mu (\[[^]]+\])",data)
    ref=dict(zip(range(6,16,2),map(arb,small)))
    ref.update({int(i):arb(x)for i,x in re.findall(r"^(\d+) (\[0\.2[^]]+\]) \d",data,re.MULTILINE)})
    assert sorted(ref)==list(range(6,128,2)),sorted(ref)
    gap=arb(0)
    for n,v in ref.items():
        L,E,_=evaluate(n)
        assert v.overlaps(L),(n,L,v)
        assert E<arb("1e-50")
        gap=max(gap,abs(v.mid()-L.mid()).upper())
    print(len(ref),"finite cross-checks overlap independent values, max midpoint difference",gap.str(8),flush=True)
    for n in (128,130,132):
        optimum,E,ns=evaluate(n)
        trial,err,_=check(n,proposal(n,0))
        assert trial.contains(optimum)
        print("unrefined and refined",n,err.str(7),E.str(7),optimum,flush=True)
        ref[n]=optimum
    assert all((ref[n]>ref[n+2] if n%6==0 else ref[n]<ref[n+2]) for n in range(6,132,2))
    print("verified step signs 6..132 using independent bounds",flush=True)
def blocks(start):
    Y=[]
    for n in range(start,start+7,2):
        a,e,w=evaluate(n)
        print(n,a,"residual",e.str(5),flush=True)
        if Y:Y[-1]=(a-Y[-1])*(n-2)**2
        Y.append(a)
    print("scaled steps",start,[q.str(14)for q in Y[:-1]],flush=True)
if __name__=="__main__":
    if len(sys.argv)==1:finite()
    else:
        for n in sys.argv[1:]:blocks(int(n))
