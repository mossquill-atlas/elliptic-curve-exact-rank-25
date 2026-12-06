"""Replay both point matrices, the torsion test, and the point-to-ideal map."""
import json, math
from fractions import Fraction as F
from pathlib import Path

def check(x, msg):
    if not x:
        raise ValueError(msg)

def prime(p):
    return p >= 2 and all(p % i for i in range(2, math.isqrt(p) + 1))

def inv(A):
    a, b, c, d, e = A
    B = a * a + 4 * b
    C = a * c + 2 * d
    D = c * c + 4 * e
    v = B * B - 24 * C
    w = -(B**3) + 36 * B * C - 216 * D
    return B, C, D, v, w, (v**3 - w * w) // 1728

def point(P, A):
    x, y = P
    a, b, c, d, e = A
    return y * y + (a * x + c) * y == ((x + b) * x + d) * x + e

def rank(rows, p):
    M = [list(r) for r in rows]
    k = 0
    if not M:
        return 0
    for j in range(len(M[0])):
        i = next((i for i in range(k, len(M)) if M[i][j] % p), None)
        if i is None:
            continue
        M[k], M[i] = M[i], M[k]
        iv = pow(M[k][j], -1, p)
        for i in range(k + 1, len(M)):
            f = M[i][j] * iv % p
            if f:
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[k])]
        k += 1
    return k

def cubic(x, B, C, D):
    return ((4 * x + B) * x + 2 * C) * x + D

def card(A, p):
    B, C, D, *_ = inv(A)
    return 1 + sum(
        1
        if (z := cubic(x, B, C, D) % p) == 0
        else 2
        if pow(z, (p - 1) // 2, p) == 1
        else 0
        for x in range(p)
    )

def binary(A, pts, cert):
    B, C, D, _, _, disc = inv(A)
    p = cert["torsion_test_prime"]
    check(
        prime(p)
        and p > 2
        and disc % p
        and all(cubic(x, B, C, D) % p for x in range(p)),
        "rational 2-torsion test",
    )
    rows = []
    for row in cert["rows"]:
        p, r = row["p"], row["root"]
        check(
            prime(p) and p > 2 and disc % p and cubic(r, B, C, D) % p == 0,
            "good prime and simple root",
        )
        bits = []
        for x, y in pts:
            if x.denominator % p == 0:
                z = 1
            else:
                u = x.numerator * pow(x.denominator, -1, p) % p
                z = (u - r) % p if u != r else (12 * r * r + 2 * B * r + 2 * C) % p
            check(z != 0, "nonzero quadratic character")
            bits.append(int(pow(z, (p - 1) // 2, p) != 1))
        check(bits == row["bits"], "binary row")
        rows.append(bits)
    check(rank(rows, 2) == len(pts), "binary rank")

def ternary(A, pts, cert):
    B, C, D, _, _, disc = inv(A)
    p = cert["no3_prime"]
    check(prime(p) and p > 3 and disc % p and card(A, p) % 3, "rational 3-torsion test")

    def group(P, Q, p, a, b):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        v, w = Q
        if x == v:
            if (y + w) % p == 0:
                return None
            m = (3 * x * x + 2 * a * x + b) * pow(2 * y, -1, p) % p
        else:
            m = (w - y) * pow(v - x, -1, p) % p
        t = (m * m - a - x - v) % p
        return t, (m * (x - t) - y) % p

    def times(P, n, p, a, b):
        out = None
        while n:
            if n & 1:
                out = group(out, P, p, a, b)
            n //= 2
            if n:
                P = group(P, P, p, a, b)
        return out

    rows = []
    for r in cert["rows"]:
        p = r["p"]
        N = r["order"]
        G = tuple(r["base"])
        check(
            prime(p)
            and p > 3
            and disc % p
            and N == card(A, p)
            and N % 3 == 0
            and N % 9 != 0,
            "3-projection group",
        )
        a = B * pow(4, -1, p) % p
        b = C * pow(2, -1, p) % p
        c = D * pow(4, -1, p) % p
        x, y = G
        check(
            (y * y - ((x + a) * x * x + b * x + c)) % p == 0
            and times(G, 3, p, a, b) is None,
            "3-generator",
        )
        lookup = {None: 0, G: 1, (x, -y % p): 2}
        vals = []
        for x, y in pts:
            if x.denominator % p:
                P = (
                    int(x.numerator * pow(x.denominator, -1, p) % p),
                    int(
                        (2 * y + A[0] * x + A[2]).numerator
                        * pow((2 * y + A[0] * x + A[2]).denominator * 2, -1, p)
                        % p
                    ),
                )
            else:
                P = None
            vals.append(lookup[times(P, N // 3, p, a, b)])
        check(vals == r["values"], "ternary row")
        rows.append(vals)
    check(rank(rows, 3) == len(pts), "ternary rank")

def hom(v, a, b, n):
    return sum(F(x) * a**i * b ** (n - i) for i, x in enumerate(v))

L = [32416, -828066, 466548]

p0 = [103008, -1076788, -478380]

q0 = [81622, -180205, 82612]

DD = [-53374213248, 239872553168, 11566653808, -91335649060, -26666192028]

EE = [-24372268764, 76235905664, -104259187849, 118525002574, -47423161625]

def fiber(a, b):
    l, p, q = [hom(v, a, b, 2) for v in (L, p0, q0)]
    d, e = [hom(v, a, b, 4) for v in (DD, EE)]
    return list(map(int, [l, d + e, p * e + q * d + p * q * (l - p - q), d * e, 0]))

def torsion(A):
    groups = [(p, card(A, p)) for p in range(5, 110) if prime(p) and inv(A)[-1] % p]
    p, n = groups[0]
    opts = {p} | {l for l in range(2, n + 1) if prime(l) and n % l == 0}
    check(
        all(any(q != l and N % l for q, N in groups) for l in opts),
        "torsion reduction test",
    )

def pointideals(A, pts, d, ub, relations):
    index = d["index"]
    check(index**2 * ub["field_discriminant"] == 256 * inv(A)[-1], "order index")
    support = {p for p, k in ub["curve_factors"] if (2 * index) % p == 0}
    check(support == set(d["primes"]), "possible odd valuation support")
    B, C, D, *_ = inv(A)
    for (x, y), (v, w, n) in zip(pts, d["generators"], strict=True):
        den = math.isqrt(x.denominator)
        check(
            den**2 == x.denominator
            and (v, w) == (4 * x.numerator, -(den**2))
            and n == 4 * den**3 * (2 * y + A[0] * x + A[2]),
            "principal generator",
        )
        check(
            v**3 - B * v * v * w + 8 * C * v * w * w - 16 * D * w**3 == n * n,
            "square norm",
        )
    rows = [[k % 2 for k in v[4]] for v in d["valuations"]]
    check(
        rank(rows, 2) == d["valuation_rank"] == 5
        and len(pts) - 5 - 1 == d["half_ideal_subgroup_dimension_at_least"],
        "half-ideal dimension",
    )
    kernels = [
        [int(i + 1 in support) for i in range(len(pts))]
        for support in relations["half_ideal_support"]
    ]
    check(
        len(kernels) == 20 and rank(kernels, 2) == 20,
        "twenty independent kernel combinations",
    )
    check(
        all(
            sum(x * y for x, y in zip(row, v)) % 2 == 0 for row in rows for v in kernels
        ),
        "even valuations of every half-ideal combination",
    )

def verify():
    root=Path(__file__).resolve().parents[2]/"certificates"/"arithmetic"
    read=lambda name: json.loads((root/name).read_text())
    E=read("curve.json"); model=list(map(int,E["ainvs"]))
    pts=[tuple(map(F,x)) for x in E["points"]]
    c=read("independence_certificate.json")
    check(read("curve.json") == json.loads((root.parents[1]/"data"/"fiber25_ICARM.json").read_text()),"point order in ICARM request")
    check(len(pts)==25 and all(point(x,model) for x in pts),"25 rational points")
    binary(model,pts,c["mod2"]); ternary(model,pts,c["mod3"]); torsion(model)
    pointideals(model,pts,read("kummer_ideals.json"),read("field_input.json"),read("principal_relations.json"))
    X=read("fiber_model.json")
    check(list(fiber(-387,257))==list(map(F,X["raw_model"])),"specialized fibration model")
    u,r,s,t=map(F,X["change"]);a,b,c,d,e=map(F,X["raw_model"])
    changed=[(a+2*s)/u,(b-s*a+3*r-s*s)/u**2,(c+r*a+2*t)/u**3,
             (d-s*c+2*r*b-(t+r*s)*a+3*r*r-2*s*t)/u**4,
             (e+r*d+r*r*b+r**3-t*c-r*t*a-t*t)/u**6]
    check(changed==model,"integral minimal fiber change")
    print("Independence modulo 2 and modulo 3, trivial torsion, parameter, and Kummer coordinates verified.")

if __name__=="__main__": verify()
