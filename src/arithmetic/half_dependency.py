"""Identify the unique relation of the twenty ordinary half-ideal classes."""
from collections import Counter
import json
from fractions import Fraction
from flint import fmpz,fmpz_poly
from finite import C,DATA,PRIME,roots,need
from unit import read_unit,value_pairs
from math import prod
from functools import reduce
c=C[3];offset=980582934370143548520
poly=fmpz_poly([c*c*C[0],c*C[1],C[2],1])
def inputs():
    pts=json.loads((DATA/'curve.json').read_text())['points']
    sets=json.loads((DATA/'principal_relations.json').read_text())['half_ideal_support']
    gp=[]
    for px,py in pts:
        x=Fraction(px);d=x.denominator
        # gamma=4 numerator(x) - denominator(x) alpha, alpha=offset-theta.
        gp.append((4*x.numerator-d*offset,d))
    return gp,sets
def root_index():
    u=[(a,b) for a,b,e in value_pairs(read_unit()) if e%2]
    gp,sets=inputs()
    rref={}
    for p in range(4001,65000):
        if not PRIME[p]:continue
        for r,e in roots(p):
            if r==p or e!=1 or c%p==0:continue
            vv=prodmod([a-b*r for a,b in u],p)
            if not vv:continue
            theta=c*r%p
            vs=[(a+b*theta)%p for a,b in gp]
            if not all(vs):continue
            flags=[int(pow(v,(p-1)//2,p)!=1) for v in vs]
            bits=sum(((sum(flags[i-1] for i in S)%2)<<j) for j,S in enumerate(sets))
            bits|=((p%4==3)<<20);bits|=(int(pow(vv,(p-1)//2,p)!=1)<<21)
            while bits&((1<<21)-1):
                j=((bits&((1<<21)-1))&-(bits&((1<<21)-1))).bit_length()-1
                if j not in rref:rref[j]=bits;break
                bits^=rref[j]
            else:need(bits==0,'consistent unit squareclass candidate')
        if len(rref)==21:break
    need(len(rref)==21,'unique candidate for a unit product')
    flags=[0]*21
    for i in reversed(range(21)):
        flags[i]=((rref[i]>>21)+sum(flags[j]*((rref[i]>>j)&1) for j in range(i+1,21)))%2
    return flags
def prodmod(ls,p):
    z=1
    for x in ls:z=z*(x%p)%p
    return z
def square_target(flags):
    u=[(a,b) for a,b,e in value_pairs(read_unit()) if e%2]
    gp,sets=inputs();idx=Counter(i for j,S in enumerate(sets) if flags[j] for i in S)
    f=[];n=0
    for a,b in u:
        if b==0:f.append(fmpz_poly([a]));continue
        f.append(fmpz_poly([c*a,-b]));n+=1
    f.extend(fmpz_poly([a,b]) for j,(a,b) in enumerate(gp,1) if idx[j]%2)
    f.append(fmpz_poly([c*c*(c if n%2 else 1)*(-1 if flags[20] else 1)]))
    while len(f)>1:
        f=[((f[i]*f[i+1])%poly) if i+1<len(f) else f[i] for i in range(0,len(f),2)]
    return f[0]
def modcoeff(x,m):
    return fmpz_poly([a%m for a in x.coeffs()])
def sqrt_rational(A):
    p=next(p for p in range(7,10000,4) if PRIME[p] and not roots(p) and c%p and
           any(int(a)%p for a in A.coeffs()))
    m=fmpz(p)
    def red(z,m):return modcoeff(z%poly,m)
    def exp(a,n):
        y=fmpz_poly([1])
        while n:
            if n%2:y=red(y*a,m)
            a=red(a*a,m);n//=2
        return y
    y=exp(red(A,m),(p**3-3)//4)
    need(red(A*y*y,m)==fmpz_poly([1]),'initial square root at inert prime')
    bound=max(int(a).bit_length() for a in A.coeffs())//2+1024
    while m.bit_length()<bound:
        m=m*m
        U=red(A,m)
        z=red(y*(3-red(U*red(y*y,m),m)),m)
        y=fmpz_poly([(k if k%2==0 else k+m)//2 for k in z.coeffs()])
    z=red(red(A,m)*y,m)
    y=fmpz_poly([k if k<=m//2 else k-m for k in z.coeffs()])
    need(y*y%poly==A,'exact square identity in the cubic field')
    return y
def verify():
    flags=root_index();ids=[i+1 for i,x in enumerate(flags[:20]) if x]
    print('Half-ideal dependency candidate',ids,'unit sign bit',flags[20],flush=True)
    A=square_target(flags);y=sqrt_rational(A)
    print('Verified exact square, integer coefficient bit lengths', [x.bit_length() for x in y.coeffs()],flush=True)
    return ids,flags[20]
if __name__=='__main__':verify()
