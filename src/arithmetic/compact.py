"""Replay compressed relations. Small factors follow from a primorial batch gcd."""
from array import array
from itertools import islice
from math import gcd, prod
import gzip
from flint import fmpz
import finite as ft

SHIFT=28
def label(p,r): return (p<<SHIFT)+r

def norm(a,b):
    c0,c1,c2,c3=ft.C
    return abs(((c3*a+c2*b)*a+c1*b*b)*a+c0*b**3)

def small_radicals(vals,primorial):
    levels=[list(map(fmpz,vals))]
    while len(levels[-1])>1:
        prev=levels[-1]
        levels.append([prev[i]*prev[i+1] if i+1<len(prev) else prev[i]
                       for i in range(0,len(prev),2)])
    rem=[primorial % levels[-1][0]]
    for level in reversed(levels[:-1]):
        rem=[rem[i//2]%n for i,n in enumerate(level)]
    return [int(n.gcd(r)) for n,r in zip(levels[0],rem)]

def admit(outside,known):
    outside=[v for v in outside if v not in known]
    ft.need(len(outside)==1,"one new prime occurrence in the ordinary ideal group")
    known.add(outside[0])

def expand(known):
    primorial=fmpz(prod(p for p in range(2,ft.BOUND) if ft.PRIME[p]))
    total=free=0
    with gzip.open(ft.DATA/"extensions.gz","rt") as f:
        while batch:=list(islice(f,512)):
            records=[]
            for st in batch:
                if st.startswith("f:"):
                    records.append((0,int(st[2:]),[],1))
                else:
                    ab,remaining=st.strip().split(":")
                    a,b=map(int,ab.split(","))
                    ft.need(gcd(a,b)==1 and a!=0,"primitive compact record")
                    records.append((a,b,[int(h,16) for h in remaining.split(",") if h],norm(a,b)))
            radicals=small_radicals([r[3] for r in records],primorial)
            for (a,b,listed,n),g in zip(records,radicals):
                total+=1
                if a==0:
                    free+=1
                    ft.need(ft.BOUND<=b<=ft.LIMIT and ft.PRIME[b],"free prime")
                    rr=ft.roots(b)
                    ft.need(len(rr)==3 and all(e==1 for _,e in rr),"completely split free relation")
                    admit([label(b,r) for r,_ in rr],known)
                    continue
                # Strip exactly the part supported on the small base.
                while g>1:
                    n//=g
                    g=gcd(n,g)
                for p in listed:
                    ft.need(ft.BOUND<=p<=ft.LIMIT and ft.PRIME[p] and n%p==0,"listed large factor")
                    n//=p
                ft.need(ft.BOUND<=n<=ft.LIMIT and ft.PRIME[n],"last large factor")
                large_labels=[]
                for p in listed+[n]:
                    r=a*pow(b,-1,p)%p if b%p else p
                    large_labels.append(label(p,r))
                admit(large_labels,known)
    print(f"{total} extension relations ({free} rational-prime relations), {len(known)} labels.")
    return known

def verify():
    return expand({label(p,r) for p,r in ft.verify()})
