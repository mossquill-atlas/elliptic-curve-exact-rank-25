"""An ordinary integral generation certificate for the original small-prime subgroup."""
import gzip
from collections import Counter
from math import gcd,prod
from finite import C,DATA,PRIME,LIMIT,small,roots,need
from compact import label,norm

def factors(s,authenticate=True):
    if s.startswith('f:'):
        p=int(s[2:])
        rr=roots(p)
        need(2<=p<=LIMIT and PRIME[p] and sum(e for _,e in rr)==3,"rational prime and full splitting into degree one")
        return [label(p,r) for r,e in rr for _ in range(e)]
    ab,rest=s.strip().split(':')
    a,b=map(int,ab.split(','))
    pp=[int(x,16) for x in rest.split(',')]
    if authenticate:
        need(gcd(a,b)==1 and all(2<=p<=LIMIT and PRIME[p] for p in pp)
             and prod(pp)==norm(a,b),"signed core norm identity")
    return [label(p,a*pow(b,-1,p)%p if b%p else p) for p in pp]

def verify():
    original={label(p,r) for p,r in small()}
    parents={label(*map(int,line.split())) for line in (DATA/"ordinary_seed.txt").read_text().splitlines()}
    size=len(parents)
    need(parents<=original and {v for v in original if v>>28<80}<=parents,"ordinary seed and fractional ideal support")
    steps=0
    for line in gzip.open(DATA/"ordinary_reductions.gz","rt"):
        outside=[v for v in factors(line.strip()) if v not in parents]
        need(len(outside)==1,"integral generator elimination")
        parents.add(outside[0]);steps+=1
    need(original<=parents,"the seed generates all 6801 small classes")
    print(f"The ordinary subgroup has {size} specified generators after {steps} integral eliminations.")
    return size,steps
