"""Verify the geometric origins of the 25-point input with exact rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
import json
import math
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src/arithmetic"))
from points import point, rank, check, hom, inv, fiber

def add(P, Q, A):
    if P is None:
        return Q
    if Q is None:
        return P
    a, b, c, d, _ = A
    x, y = P
    u, v = Q
    if x != u:
        m = (v - y) / (u - x)
    elif y + v + a * x + c == 0:
        return None
    else:
        m = (3 * x * x + 2 * b * x + d - a * y) / (2 * y + a * x + c)
    X = m * m + a * m - b - x - u
    return (X, -(m + a) * X - y + m * x - c)


def mul(P, n, A):
    if n < 0:
        return mul((P[0], -P[1] - A[0] * P[0] - A[2]), -n, A)
    Q = None
    while n:
        if n & 1:
            Q = add(Q, P, A)
        n //= 2
        if n:
            P = add(P, P, A)
    return Q


def basispoints(a, b, data):
    A = fiber(a, b)
    out = []
    for row in data["sections"]:
        x, z = hom(row[:5], a, b, 4), hom(row[5:], a, b, 6)
        out.append((x, (z - A[0] * x - A[2]) / 2))
    return A, out


def minimal(P, v):
    u, r, s, t = map(F, v)
    x, y = P
    return (x - r) / u**2, (y - s * (x - r) - t) / u**3


def coverpoint(f, a, b, A):
    s = hom(f["F"], a, b, 2)
    z = math.isqrt(int(s))
    check(z * z == s, "conic square")
    x = (hom(f["S"], a, b, 4) + z * hom(f["c"], a, b, 3)) / 2
    y = (hom(f["U"], a, b, 6) + z * hom(f["l"], a, b, 5) - A[0] * x - A[2]) / 2
    check(point((x, y), A), "conic point")
    return x, y


def cover_identity(f):
    # Both component polynomials have degree at most 12 after v^2=F(T).
    for t in range(13):
        A = fiber(t, 1)
        B, C, D, *_ = inv(A)
        Q = hom(f["F"], t, 1, 2)

        def plus(u, v):
            return (u[0] + v[0], u[1] + v[1])

        def times(u, v):
            return (u[0] * v[0] + Q * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

        x = (hom(f["S"], t, 1, 4) / 2, hom(f["c"], t, 1, 3) / 2)
        z = (hom(f["U"], t, 1, 6), hom(f["l"], t, 1, 5))
        rhs = plus(
            times(x, plus(times(x, plus(times((4, 0), x), (B, 0))), (2 * C, 0))), (D, 0)
        )
        check(times(z, z) == rhs, "quadratic-cover polynomial identity")


def run():
    span=json.loads((ROOT/"certificates/independence/construction.json").read_text())
    source=json.loads((ROOT/"data/curve.json").read_text())
    model=list(map(int,source["ainvs"]))
    points=[tuple(map(F,P)) for P in source["points"]]
    a,b=span["parameter"]
    check((a,b)==(-387,257) and len(span["sections"])==17,"section inputs")
    for sec in span["sections"]:
        check(len(sec)==12,"bounded section degrees")
    for t in range(13):
        A,S=basispoints(t,1,span)
        check(all(point(P,A) for P in S),"degree-twelve equality for every generic section")
    A,raw=basispoints(a,b,span)
    check(len(span["ordered_conic_tags"])==len(set(span["ordered_conic_tags"]))==12,"twelve lifts")
    for tag in span["ordered_conic_tags"]:
        f=span["cover_formulas"][str(tag)]
        check(all(len(f[key])<=1+degree for key,degree in [("F",2),("S",4),("c",3),("U",6),("l",5)]),"cover degrees")
        cover_identity(f)
        raw.append(coverpoint(f,a,b,A))
    matrix=[]
    for Q,row in zip(raw,span["relations"],strict=True):
        c=row["coefficients"]
        check(row["denominator"]==1 and len(c)==25,"integral relation")
        matrix.append(c)
        total=None
        for P,j in zip(points,c,strict=True):
            total=add(total,mul(P,j,model),model)
        check(total==minimal(Q,span["change"]),"exact elliptic sum")
    check(rank(matrix,2)==25,"geometric point span")
    print("17 section identities, 12 quadratic covers and 29 elliptic group identities verified.")

if __name__=="__main__": run()
