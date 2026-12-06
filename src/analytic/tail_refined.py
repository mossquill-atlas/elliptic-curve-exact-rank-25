"""Convex interpolation of the negative part of the signed Euler weight."""
from analytic import *
def large_power_error():
    P=1000000;return sum((arb(1)/(p*(p-1)) for p in pr(P) if p>10000),arb(1)/P)
def one_tail(ws,k):
    A=[ball(a) for a,w in ws];weights=[ball(w) for a,w in ws]; U=arb(limit_value(k)).log()
    must(limit_value(k)>7713133853,'Dusart threshold')
    eta=arb(1)/(100*U*U);t=U;xs=[(-a*t).exp() for a in A]
    def dot(co,vs):return sum((w*v for w,v in zip(co,vs)),arb(0))
    powers=[weights,[a*w for a,w in zip(A,weights)],[a*a*w for a,w in zip(A,weights)],[a**3*w for a,w in zip(A,weights)],[a**4*abs(w) for a,w in zip(A,weights)]]
    N=(-dot(weights,xs)).max(arb(0));N0=N;I=arb(0);J=arb(0)
    for st,count in [(Q(1,8),2400),(Q(1,2),1200),(Q(2),800)]:
        h=ball(st);g=h/2;midrat=[(-a*g).exp() for a in A];rat=[r*r for r in midrat]
        for it in range(count):
            mid=[v*r for v,r in zip(xs,midrat)];end=[v*r for v,r in zip(xs,rat)]
            n1=(-dot(weights,end)).max(arb(0));l1=abs(dot(powers[1],mid))
            m2=abs(dot(powers[2],mid))+g*abs(dot(powers[3],mid))+g*g*dot(powers[4],xs)/2
            z=(h/t).log1p();c1=1-(t/h)*z;c0=z-c1
            I+=c0*N+c1*n1+z*h*h*m2/8
            J+=z*(l1+g*m2)
            t+=h;xs=end;N=n1
    I+=sum((abs(w)*v/(a*t) for a,w,v in zip(A,weights,xs)),arb(0))
    J+=sum((abs(w)*v/t for w,v in zip(weights,xs)),arb(0))
    return 3*(I+eta*(N0/U+J+(1+1/U)*I))
