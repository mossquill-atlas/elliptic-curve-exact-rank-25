"""Second quadrature of the prime tail and a larger prime-power bound."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src/analytic"))
from analytic import *
from pathlib import Path
import sys
from band_bound import verify_band
import strip_certificate as strip
def one_tail(ws,k):
    A=[ball(a) for a,w in ws]; W=[ball(w) for a,w in ws]
    U=arb(limit_value(k)).log();epsilon=arb(1)/(100*U*U)
    must(limit_value(k)>7713133853,'Dusart 2010, Theorem 5.2, eta_2=0.01')
    t=U; values=[(-a*t).exp() for a in A]
    N0=(-sum((w*x for x,w in zip(values,W)),arb(0))).max(arb(0))
    total=arb(0);dif=arb(0)
    for step,count in [(Q(1,16),4800),(Q(1,2),1400),(Q(2),600)]:
        delta=ball(step);half=delta/2
        mids=[(-a*half).exp() for a in A];rat=[r*r for r in mids]
        for dummy in range(count):
            mid=[v*r for r,v in zip(mids,values)]
            l0=sum((w*v for w,v in zip(W,mid)),arb(0))
            l1=sum((a*w*v for a,w,v in zip(A,W,mid)),arb(0))
            l2=sum((a*a*abs(w)*v for a,w,v in zip(A,W,values)),arb(0))
            upper=(-l0+half*abs(l1)+half*half*l2/2).max(arb(0))
            measure=(delta/t).log1p()
            total+=upper*measure; dif+=(abs(l1)+half*l2)*measure
            values=[r*v for r,v in zip(rat,values)];t+=delta
    total+=sum((abs(w)*v/(a*t) for a,w,v in zip(A,W,values)),arb(0))
    dif+=sum((abs(w)*v/t for w,v in zip(W,values)),arb(0))
    return 3*(total+epsilon*(N0/U+dif+(1+1/U)*total))

def check(path):
    strip.run()
    j=json.loads(Path(path).read_text())
    ws=[(Q(x,j["shift_den"]),Q(y,j["den"])) for x,y in zip(j["shifts"],j["weights"])]
    ctx.prec=192
    must(not j.get("inner") and j["cutoff_power"]==42, "single rectangle at 2^42")
    verify_band(ws)
    rows,_=readrows(j["cutoff_power"])
    sums,mass=log_components(ws,rows)
    finite=sum((v*ball(w) for v,(_,w) in zip(sums,ws)),arb(0))
    # The integer sum over all n>10,000 of 1/(n(n-1)) is exactly 1/10,000.
    prime_powers=3*norms(ws,int(j.get("norm_horizon",240)),0)/10000
    rounding=norms(ws,int(j.get("norm_horizon",240)),1)*mass/8192
    T=one_tail(ws,j["cutoff_power"])
    bound=(finite+prime_powers+rounding+T).exp()
    print("Second quadrature cap",bound,flush=True)
    return bound


if __name__=='__main__':
    value=check(ROOT/'certificates/analytic_residue/weights.json')
    must(value < 4*arb('6.85871253248647'),'independent quadrature closes the index')
