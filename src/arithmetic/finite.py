"""Verify the finite factor base and every prime admitted by a new relation."""
from collections import Counter
from itertools import chain
from math import gcd, isqrt, prod
from pathlib import Path
import gzip
from flint import nmod_poly

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "certificates" / "arithmetic"
C = (-4011251136440464217886807937, -3817427953022572466781808,
     -2941748803110430645561, 340009153735680000)
BOUND = 67631
LIMIT = 2**27
INFINITY = (2, 13, 17, 23, 31, 43)
# These exponents of (1,beta) modulo two are checked in verify_field.gp.
J = frozenset((p, p) for p in INFINITY)

def need(ok, name):
    if not ok:
        raise ArithmeticError(name)

def sieve(n):
    flags = bytearray(b'\1') * (n+1)
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = bytes((n-p*p)//p+1)
    return flags

PRIME = sieve(LIMIT)

def roots(p):
    finite = [(int(x), int(e)) for x, e in nmod_poly(list(C), p).roots()]
    missing_leading = 3 - nmod_poly(list(C), p).degree()
    if missing_leading:
        finite.append((p, missing_leading))
    return finite

def small():
    return {(p,r) for p in range(2,BOUND) if PRIME[p] for r,_ in roots(p)}

def row(spec):
    if spec.startswith("f:"):
        p = int(spec[2:])
        need(2 <= p <= LIMIT and PRIME[p], "free relation prime")
        rr = roots(p)
        need(sum(e for r,e in rr) == 3, "free relation splitting")
        return {(p,r) for r,e in rr if e % 2}
    ab, factors = spec.split(":")
    a,b = map(int, ab.split(","))
    pp = [int(h,16) for h in factors.split(",") if h]
    need(gcd(a,b) == 1 and all(2 <= p <= LIMIT and PRIME[p] for p in pp),
         "primitive pair and proven primes")
    c0,c1,c2,c3 = C
    value = ((c3*a + c2*b)*a + c1*b*b)*a + c0*b**3
    need(prod(pp) == abs(value), "complete norm factorization")
    result = set(J)
    for p, ex in Counter(pp).items():
        if ex % 2:
            r = a * pow(b,-1,p) % p if b%p else p
            result.symmetric_difference_update(((p,r),))
    return result

def open_lines(name):
    with gzip.open(DATA/name,"rt") as f:
        for s in f:
            yield s.strip()

def verify():
    base = small()
    index = {a:i for i,a in enumerate(sorted(base))}
    pivots = {}
    nrows = 0
    for s in open_lines("relations_base.txt.gz"):
        nrows += 1
        v = 0
        for a in row(s):
            j = index.setdefault(a,len(index))
            v ^= 1 << j
        while v:
            k = v.bit_length()-1
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    within = sum(i < len(base) for i in pivots)
    need((len(base),within,nrows) == (6801,6782,13329), "finite span dimension")
    print(f"{nrows} exact relations, {len(base)} base labels, {within} independent supported rows.")
    return base

if __name__ == "__main__":
    verify()
