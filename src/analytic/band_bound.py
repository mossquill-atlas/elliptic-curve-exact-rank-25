from analytic import *
from strip_certificate import LO, HI, DEPTH
def verify_band(ws):
    # In the full reflected strip these five edges bound the remaining domain.
    z=Q(0);d=DEPTH
    corners=[(kernel_horizontal(ws,z),z,LO*LO,True),
             (kernel_horizontal(ws,z),HI*HI,None,False),
             (kernel_horizontal(ws,d),LO*LO,HI*HI,False)]
    for y in [LO,HI]:
        pp=defaultdict(Q)
        for a,w in [(Q(0),Q(-1))]+ws:
            h=(a+Q(1,2))**2
            pp[((h+y*y)**2,2*(y*y-h),Q(1))]+=w
        corners.append((pp,(Q(1,2)-d)**2,Q(1,4),False))
    return sum(test_line(pp,l,r,z,inf) for pp,l,r,inf in corners)
