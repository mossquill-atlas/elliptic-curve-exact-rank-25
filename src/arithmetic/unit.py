"""Certify an ordinary unit, its real logarithm and saturation modulo torsion."""
import gzip,json
from collections import Counter
from math import prod
from pathlib import Path
from flint import arb,ctx,fmpz_poly
from finite import C,DATA,PRIME,LIMIT,roots,need
from ordinary_generators import factors
from compact import label
INDEX_FACTORS={2:13,3:4,5:4,11:2,13:1,17:1,23:1,31:1,43:1}
def read_unit():
    rows=json.load(gzip.open(DATA/'regulator_unit.json.gz','rt'))
    return [(s,int(e)) for s,e in rows]
def value_pairs(u):
    pairs=[]
    for s,e in u:
        if s.startswith('f:'):
            a,b=int(s[2:]),0
        else:
            a,b=map(int,s.split(':')[0].split(','))
        pairs.append((a,b,e))
    return pairs
def exact_log(u):
    valuations=Counter()
    for spec,k in u:
        for p in factors(spec): valuations[p]+=k
        if not spec.startswith('f:'):
            for p,e in INDEX_FACTORS.items(): valuations[label(p,p)]-=k*e
    need(not any(valuations.values()),'the represented element has trivial principal ideal')
    bits=max(abs(e).bit_length() for s,e in u)+280
    ctx.prec=bits
    beta,= [z.real for z,m in fmpz_poly(list(C)).complex_roots() if z.imag.is_zero()]
    v=sum((e*abs(a-b*beta).log() for a,b,e in value_pairs(u)),arb(0))
    need(v>24025190679358448571391228403512843858782 and
         v<24025190679358448571391228403512843858783,'real logarithm enclosure')
    ctx.prec=192
    return +v
def symbol(pairs,m,p,r):
    y=1
    for a,b,e in pairs:
        v=(a-b*r)%p
        if not v:return 0
        t=e % m
        if t:y=y*pow(v,t,p)%p
    return pow(y,(p-1)//m,p)
def verify(upper=25500):
    u=read_unit(); v=exact_log(u);pairs=value_pairs(u)
    data=json.loads((DATA/'unit_residues.json').read_text())
    from math import isqrt
    for ell in range(2,upper+1):
        if not PRIME[ell]:continue
        m,p,r,y=data[str(ell)]
        need(m==ell and p<=LIMIT and PRIME[p] and (p-1)%(2*m if m==2 else m)==0
             and (C[3]%p)!=0 and sum(c*r**i for i,c in enumerate(C))%p==0
             and 0<=r<p and 1<y<p and symbol(pairs,m,p,r)==y,'unit power exclusion')
    print(f'{len(u)} factors give log|unit|={v}. Saturation witnesses through {upper}.',flush=True)
    return v
