"""Rigorous complex-cubic theta inequalities, with integer convolution and Arb."""
from collections import Counter
from math import comb
from flint import arb, ctx, fmpz_poly, fmpz_series
from finite import need, verify

K = 64  # prime log-norm mesh
J = 16  # kernel and t mesh
L = 64  # integration mesh in log_2(u)
MAX = 204
BITS = 320
FIX = 1 << BITS
D = 532608444802886936785848881240332494358714329670280147818951130300137672119569287361770247844

def low(x):
    return int(x.lower().floor().unique_fmpz())

def high(x):
    return int(x.upper().ceil().unique_fmpz())

def counts(norms, up):
    groups = Counter()
    for p in norms:
        pk = p**K
        m = (pk-1).bit_length() if up else pk.bit_length()-1
        groups[m] += 1
    length = K*MAX+1
    # Build the denominator of the rounded Euler product exactly.
    polys = []
    for m,b in groups.items():
        z = [0]*(min(b,(length-1)//m)*m+1)
        for i in range(0,len(z),m):
            j = i//m
            z[i] = (-1)**j*comb(b,j)
        polys.append(fmpz_poly(z))
    while len(polys)>1:
        polys = [polys[i].mul_low(polys[i+1],length) if i+1<len(polys) else polys[i]
                 for i in range(0,len(polys),2)]
    ctx.cap = length
    coeffs = (1/fmpz_series(polys[0].coeffs(),prec=length)).coeffs()
    bins = [0]*(MAX*J+1)
    for m, c in enumerate(coeffs):
        ix=(m*J+K-1)//K if up else m*J//K
        bins[ix]+=int(c)
    need(min(bins)>=0, "nonnegative Euler coefficients")
    return bins,groups

def kernel():
    # Cover y from 2^(-MAX) to 2^10; outside the top the kernel is negligible.
    pi=arb.pi(); two=arb(2); h0=-260*L; h1=4*L
    zlo=-MAX*J; zhi=10*J
    def boxes(exponents, factor, exponent_scale):
        lo=[];hi=[]
        for e in exponents:
            v=((-factor)*two**(arb(e*exponent_scale)/L)).exp()*FIX
            lo.append(max(0,low(v)));hi.append(high(v))
        return lo,hi
    al,ah=boxes(range(h0,h1+1),pi,2)
    bmin=zlo*(L//J)-h1
    bmax=zhi*(L//J)-h0
    bl,bh=boxes(range(bmin,bmax+1),2*pi,1)
    # On u in [u_i,u_(i+1)] use A_(i+1) B_(z-i) for the lower bound.
    # For the upper bound use A_i B_(z-i-1).
    cl=fmpz_poly(al[1:])*fmpz_poly(bl)
    ch=fmpz_poly(ah[:-1])*fmpz_poly(bh)
    scale=2*two.log()/(L*FIX)
    lower=[];upper=[]
    for j in range(zlo,zhi+1):
        n=j*(L//J)-h0-bmin
        lower.append(max(0,low(arb(cl[n])*scale)))
        upper.append(high(arb(ch[n-1])*scale)+1)
    # The two omitted Mellin quadrature tails together are less than 1/FIX.
    v=2*pi*two**(260-MAX); w=pi*256
    need(2*(-v).exp()/v + (-w).exp()/w < 1/arb(FIX), "kernel integral tails")
    need(upper[-1]<=65536, "large-y kernel")
    return zlo, lower, upper

def theta_tables(norms):
    """Certified at 2^(j/J), 0 <= j <= MAX*J."""
    ctx.prec=BITS+120
    lo,_=counts(norms,True)
    hi, groups=counts(norms,False)
    zlo,kl,ku=kernel()
    # For m<=MAX*J and y>2^10 drop in the lower sum; add ku[-1] in the upper.
    n=MAX*J
    def convolve(a,w):
        return fmpz_poly(a)*fmpz_poly(list(reversed(w)))
    ml=convolve(lo,kl);mu=convolve(hi,ku)
    last=10*J
    larger=sum(hi); upper_error=larger*ku[-1]
    # Bound the infinite tail for rounded log-norm > MAX.
    # W(z) <= exp(-3*pi*(1-2^(-2/3))*z^(2/3)) * 2/z.
    # This estimate will be used ONLY when the argument t <= 2^176.
    two=arb(2); E=arb(1)
    for m,b in groups.items(): E*=(1-two**(-arb(m)/K))**(-b)
    cutoff=two**(MAX-176)
    exponent=3*arb.pi()*(1-two**(-arb(2)/3))*cutoff**(arb(2)/3)
    need(2*two**176*E*(-exponent).exp()<1/arb(FIX), "infinite Euler tail")
    lowtab={j:(int(ml[j+last]) if j+last>=0 else 0) for j in range(-40*J,n+1)}
    hitab={j:(int(mu[j+last]) if j+last>=0 else 0)+upper_error+1 for j in range(-40*J,176*J+1)}
    return lowtab,hitab

def prove(norms, debug=False, residue_upper=93):
    lower,upper=theta_tables(norms)
    # Integral binary bracket for sqrt(D).
    M=(D**(J//2)).bit_length()-1
    need(2**(2*M)<=D**J<2**(2*(M+1)), "square-root bracket")
    pi=arb.pi(); sqrtD=arb(D).sqrt()
    out=[]
    for j in range(1,30):
        C=2**j; start=max(j-3,0)*J
        # Uniform positivity at t <= 2^(start/J) by dilation of the integral.
        small=3*pi*(arb(C)**(arb(2)/3)-arb(C)**(-arb(2)/3))*arb(2)**(-arb(2*start)/(3*J))
        if not small > arb(C).log(): continue
        # For the initial t-grid segments the dual argument may be below 1.
        # Use monotonicity and the certified upper value at 1 in those segments.
        diffs=[lower[i+j*J]-C*upper[max(0,i+1-j*J)] for i in range(start,M+1)]
        if min(diffs)<=0:
            if debug: print("insufficient two-sided bound at scale",C,"grid",start+diffs.index(min(diffs)))
            continue
        # Use a narrower independent bracket of the fixed sqrt(D), same grid here.
        diff=diffs[-1]
        index=arb(residue_upper)*sqrtD*(C-1)*FIX/(2*pi*diff)
        out.append((high(index),j,diff,min(diffs),len(diffs)))
    need(bool(out),"at least one positive Hecke difference")
    best=min(out)
    print("Best positive scale, index upper, exponent, grid cells:",2**best[1],best[0],best[0].bit_length()-1,best[4])
    return best,out

if __name__=="__main__":
    from array import array
    import compact
    labels=compact.verify()
    norms=array("I",(key>>compact.SHIFT for key in labels))
    del labels
    prove(norms,True)
