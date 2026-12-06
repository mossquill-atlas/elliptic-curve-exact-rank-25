"""Unconditional bounds for the residue of the specified complex cubic field."""
from pathlib import Path
from fractions import Fraction as Q
import json, sys, math, time
from collections import defaultdict
from flint import arb,acb,fmpq,fmpq_poly,nmod_poly,ctx
HERE=Path(__file__).resolve().parents[2]/'certificates'/'prime_classification'
D=532608444802886936785848881240332494358714329670280147818951130300137672119569287361770247844
C=(-4011251136440464217886807937,-3817427953022572466781808,-2941748803110430645561,340009153735680000)
def must(a,name):
    if not a:raise ArithmeticError(name)
def ball(x):return arb(x.numerator)/x.denominator
def flq(x):return fmpq(x.numerator,x.denominator)
def rational(x):return Q(int(x.p),int(x.q))
def pr(n):
    good=bytearray([1])*(n+1);good[:2]=bytes(2)
    for p in range(2,math.isqrt(n)+1):
        if good[p]:good[p*p::p]=bytes((n-p*p)//p+1)
    return [i for i in range(2,n+1) if good[i]]
BOUNDARY_CERTIFICATES = []

def real_count(poly):
    if poly.degree()<=0:return 0
    poly=poly//poly.gcd(poly.derivative())
    a=poly;b=poly.derivative()
    ends=[[],[]]
    while not a.is_zero():
        lead=a.leading_coefficient()
        s=1 if lead>0 else -1
        ends[0].append(s*(-1 if a.degree()%2 else 1));ends[1].append(s)
        if b.is_zero():break
        r=-(a%b)
        if not r.is_zero():r=r/abs(r.leading_coefficient())
        a,b=b,r
    def v(s):return sum(a!=b for a,b in zip(s,s[1:]))
    return v(ends[0])-v(ends[1])

def all_real(poly):
    roots=poly.numer().complex_roots()
    must(sum(m for _,m in roots)==poly.degree(),'all polynomial roots enclosed')
    out=[]
    for z,m in roots:
        if z.imag.is_zero():out.append(z.real)
        else:must(not z.imag.contains(0),'ambiguous real root')
    must(real_count(poly)==len(out),'exact Sturm count of distinct real roots')
    return out
def stationary(shifts):
    # All log arguments are monic polynomials with rational coefficients.
    num,den=fmpq_poly([]),fmpq_poly([1])
    for pp,w in shifts.items():
        if not w:continue
        p=fmpq_poly([flq(v) for v in pp])
        num=num*p+flq(w)*p.derivative()*den; den*=p
    if num.is_zero():return []
    return all_real(num//num.gcd(den))
def kernel_horizontal(ws,dd):
    polys=defaultdict(Q)
    for a,w in [(Q(0),Q(-1))]+ws:
        for e in [dd+a,1-dd+a]: polys[(e*e,Q(1))]+=w
    return polys
def test_line(polys,lower,upper,threshold,allow_inf=False):
    polys={k:w for k,w in polys.items() if w}
    # Here a zero of the denominator of the original kernel has known limit +infinity.
    lb=ball(lower); ub=None if upper is None else ball(upper)
    def val(x):
        total=arb(0)
        for poly,w in polys.items():
            arg=arb(0)
            for a in reversed(poly): arg=arg*x+ball(a)
            if arg.is_zero() and allow_inf and w<0:return None
            must(arg>0,'logarithm of positive real')
            total+=ball(w)*arg.log()
        return total
    check=[lb]
    if ub is not None:check.append(ub)
    else:must(threshold<=0,'kernel limit at infinity')
    for r in stationary(polys):
        if r<lb or (ub is not None and r>ub):continue
        check.append(r)
    values = [val(x) for x in check]
    BOUNDARY_CERTIFICATES.append({
        'range': [str(lower), None if upper is None else str(upper)],
        'logarithmic_terms': len(polys),
        'endpoints_and_stationary_values': [
            {'coordinate':str(x), 'kernel': '+infinity' if v is None else str(v)}
            for x,v in zip(check,values)],
        'limit_at_infinity': '0' if upper is None else None})
    obs = [z for z in values if z is not None]
    must(all(z>ball(threshold) for z in obs),f'zero kernel failed {[float(x) for x in obs]}')
    return len(obs)
def small_factors():
    for p in pr(10000):
        f=nmod_poly(list(C),p);rs=f.roots()
        ds=[1]*len(rs);order=sum(int(m) for _,m in rs)
        if f.degree()<3:ds.append(1);order+=3-f.degree()
        if order!=3:ds.append(3-order)
        yield p,ds
def limit_value(key):
    return 3*2**40 if key=="42a" else 2**int(key)
def partitions(power):
    ends=[27,36,39,40,41,42,43,44,45]
    must(power in ends or power=='42a','supported endpoint')
    for i,e in enumerate(ends):
        if e==42 and power=='42a':
            yield 2**41,'42a',HERE/'bins42a'
            return
        yield 10000 if not i else (1<<ends[i-1]),e,HERE/('bins%d'%e)
        if e==power:return
def readrows(power):
    rows=[];counts=[0]*3
    for first,end,path in partitions(power):
        last=limit_value(end); prev=-1;local=[0]*3
        for row in path.read_text().splitlines():
            b,x,y,z=map(int,row.split());k,j=divmod(b,4096)
            l=(1<<k)+(j<<(k-12));h=l+(1<<(k-12))
            must(b>prev and l<last and h>first and min(x,y,z)>=0,'histogram range and order')
            prev=b;local=[u+v for u,v in zip(local,[x,y,z])]
            rows.append((b,3*x+2*y))
        counts=[u+v for u,v in zip(counts,local)]
    return rows,counts
def norms(ws,upto,order):
    # Uniform bounds for W and the derivative factor of W(u)/exp(u).
    # Taylor's formula at each midpoint with an absolute second-order remainder.
    terms=[(ball(a),ball(w)*(1+ball(a))**order) for a,w in ws]
    start=arb(10000).log();step=arb(1)/16;t=start+step/2
    factors=[((-a*t).exp(),(-a*step).exp(),abs(w)*a*a*(a*step/2).exp()) for a,w in terms]
    vals=[x for x,y,z in factors];ups=arb(0)
    for ii in range(int((upto-float(start))*16)+2):
        center=sum((w*v for (_,w),v in zip(terms,vals)),arb(0))
        deriv=sum((a*w*v for (a,w),v in zip(terms,vals)),arb(0))
        rest=sum((r*v for (_,_,r),v in zip(factors,vals)),arb(0))
        bound=abs(center)+abs(deriv)*step/2+rest*step*step/8
        ups=ups.max(bound)
        vals=[v*h for v,(_,h,_) in zip(vals,factors)]
    tail=sum((abs(w)*v for (a,w),v in zip(terms,vals)),arb(0))*max((a*step).exp() for a,w in terms)
    return ups.max(tail)
def log_components(ws,rows):
    al=[ball(a) for a,w in ws]; ss=[1+a for a in al]; pi=arb.pi()
    arch=[a*(arb(D).log()/2-(2*pi).log())+s.lgamma()+2*s.zeta().log() for a,s in zip(al,ss)]
    for p,deg in small_factors():
        for i,s in enumerate(ss):
            t=arb(p)**(-s)
            arch[i]+=3*(1-t).log()-sum(((1-t**f).log() for f in deg),arb(0))
    # p0 = 2^k (1+(j+1/2)/4096). Aggregate the exact integer counts before evaluating.
    inds={k for b,_ in rows for k in [b//4096]};by={k:[0]*4096 for k in inds}
    for b,m in rows:by[b//4096][b%4096]+=m
    tmp=[(arb(8193+2*j)/8192).log() for j in range(4096)]
    vals=[[(-s*v).exp() for v in tmp] for s in ss]
    mass=arb(0)
    inv=[1/(1+arb(j)/4096) for j in range(4096)]
    for k,ys in by.items():
        B=arb(2)**k
        mass+=sum((y*inv[j] for j,y in enumerate(ys) if y),arb(0))/B
        for i,s in enumerate(ss):
            corr=sum((y*x for y,x in zip(ys,vals[i]) if y),arb(0))
            arch[i]-=B**(-s)*corr
    return arch,mass
