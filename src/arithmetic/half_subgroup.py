"""Compare every half ideal to an order-two ideal class on the small-prime support."""
from collections import Counter
from functools import lru_cache
import gzip,json
from half_dependency import inputs,poly,sqrt_rational
from half_dependency import c
from unit import read_unit,INDEX_FACTORS
from finite import C,DATA,need
from ordinary_generators import factors
from compact import label
from flint import fmpz_poly
@lru_cache(None)
def element(spec):
    ex=Counter(factors(spec))
    if spec.startswith('f:'):
        return ex,fmpz_poly([int(spec[2:])]),0,1
    a,b=map(int,spec.split(':')[0].split(','))
    norm=((C[3]*a+C[2]*b)*a+C[1]*b*b)*a+C[0]*b**3
    for p,e in INDEX_FACTORS.items():ex[label(p,p)]-=e
    return ex,fmpz_poly([c*a,-b]),1,(1 if norm>0 else -1)
def verify():
    seed={label(*map(int,l.split())) for l in (DATA/'ordinary_seed.txt').read_text().splitlines()}
    cert=json.load(gzip.open(DATA/'half_subgroup.json.gz','rt'))
    gp,sets=inputs();u=dict(read_unit())
    need(len(cert)==len(sets)==20,'twenty comparisons')
    rootsizes=[]
    for item,subset in zip(cert,sets):
        vals=Counter();raw=item['rows']
        for spec,k in raw.items():
            for p,e in element(spec)[0].items():vals[p]+=k*e
        need(all(e%2==0 and (p in seed or e==0) for p,e in vals.items()),
             'the comparison ideal has even divisor supported on the 1082 primes')
        parity={s for s,e in raw.items() if e%2}
        if item['unit']:parity.symmetric_difference_update(s for s,e in u.items() if e%2)
        ds=0;sign=1;L=[]
        for s in sorted(parity):
            _,el,den,sgn=element(s);L.append(el);ds+=den;sign*=sgn
        L.extend(fmpz_poly(list(gp[j-1])) for j in subset)
        # Known point Kummer classes have positive norm. Include the rational
        # sign to make the unique real embedding positive.
        L.append(fmpz_poly([sign*c*c*(c if ds%2 else 1)]))
        while len(L)>1:
            L=[L[i]*L[i+1]%poly if i+1<len(L) else L[i] for i in range(0,len(L),2)]
        rt=sqrt_rational(L[0])
        rootsizes.append(max(x.bit_length() for x in rt.coeffs()))
    print('All twenty half ideals lie in the certified ordinary subgroup. Largest square-root coefficient:',
          max(rootsizes),'bits.',flush=True)
    return rootsizes
if __name__=='__main__':verify()
