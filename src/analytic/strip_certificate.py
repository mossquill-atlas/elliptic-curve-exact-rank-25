"""Exclude a thin strip for the cubic Artin L-function with a nonnegative S3 test."""
from analytic import *
from flint import acb_series
ORDINATE_CERTIFICATES = []
SHIFT=Q(7,5000); COMP=Q(13,8); LAMBDA=Q(4,9)
DEPTH=Q(19,20000); LO=Q(1,50); HI=Q(1,2)
def stechkin():
    # Clear denominators in the reflected Poisson kernels. z=beta(1-beta).
    import sympy as sy
    t,v=sy.symbols('t v');z=v/(4*(1+v))
    a=sy.Rational(1+SHIFT);b=sy.Rational(COMP);c=sy.Rational(LAMBDA)
    def terms(s):
        e=2*s-1;m=s*(s-1)+z
        return e*(m+t),m*m+(e*e-2*m)*t+t*t
    wa,da=terms(a);wb,db=terms(b)
    poly=sy.Poly(sy.cancel((wa*db-c*wb*da)*(1+v)**3),v,t)
    must(all(x>0 for x in poly.coeffs()),'Stechkin polynomial')
    return len(poly.coeffs())
def run():
    ORDINATE_CERTIFICATES.clear()
    ctx.prec=128;ctx.cap=2
    primes=[3,11,43,1009,8291,3537192985357214740145572995111927363791,5994502599244454028968973897143965500359]
    from flint import fmpz
    must(all(fmpz(p).is_prime() for p in primes+[23]) and len(set(primes+[23]))==8,'fundamental discriminant primes')
    dd=-math.prod(primes);must(dd%4==3 and -4*dd*23**2==D,'quadratic resolvent conductor')
    k=stechkin()
    a=ball(SHIFT);s=1+a;S=ball(COMP);la=ball(LAMBDA);d=ball(DEPTH)
    lower=1/(a+d)-la*(1/(S-1)+1/(S-d))
    b=Q(9,16);q=[Q(1,2)+b+b*b,Q(3,4)+2*b+b*b,Q(1,2)+b,Q(1,4)]
    c=[ball(x/q[1]) for x in q]
    A=arb(D).log()/2-(2*arb.pi()).log();B=arb(D//529).log()/2-arb.pi().log()/2
    def arch(p):
        zz=acb_series([p,1],prec=2).zeta()
        nz=-(zz[1]/zz[0]).real
        return A+p.digamma().real+(B+((p+1)/2).digamma().real/2+nz)/2
    base=c[0]*(arch(acb(s))-la*arch(acb(S)))
    def upper(left,right):
        t=ball(left).union(ball(right));return base+sum(w*(arch(acb(s,j*t))-la*arch(acb(S,j*t))) for j,w in enumerate(c) if j)
    maxobs=arb(0);num=0
    def visit(l,r,depth):
        nonlocal maxobs,num
        obs=upper(l,r)
        if obs.is_finite() and obs<lower:
            ORDINATE_CERTIFICATES.append(dict(left=str(l), right=str(r), upper=str(obs.upper()), zero_lower=str(lower.lower())))
            maxobs=maxobs.max(obs.upper());num+=1
            return
        must(depth<18,'unresolved zero-free cell')
        m=(l+r)/2;visit(l,m,depth+1);visit(m,r,depth+1)
    for i in range(24):visit(LO+(HI-LO)*i/24,LO+(HI-LO)*(i+1)/24,0)
    print('Poisson polynomial coefficients',k,'ordinate cells',num,'upper',maxobs,'hypothetical zero lower',lower,flush=True)
    return True
if __name__=='__main__':run()
