#!/usr/bin/env python3
"""Verify the exact-rank certificate on the fiber at -387/257."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SIEVE = ROOT / "src/sieve"
ANALYTIC = ROOT / "src/analytic"
ARITHMETIC = ROOT / "src/arithmetic"
sys.path[:0] = list(map(str, [SIEVE, ANALYTIC, ARITHMETIC]))

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run_checked(command, **kwargs):
    return subprocess.run(command, check=True, **kwargs)


def verify_cubic(field, curve):
    from analytic import D, C
    from constants import headers
    from flint import fmpz
    a1, a2, a3, a4, a6 = map(int, curve["ainvs"])
    require((a1, a2, a3) == (1, 0, 0), "elliptic model")
    require(field["cubic_polynomial_desc"] == [1, 1, 16*a4, 64*a6], "division field")
    require(field["field_discriminant"] == -D, "analytic conductor")
    d, c, b, a = C
    binary_disc = b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
    require(binary_disc == -D, "projective cubic discriminant")
    for filename, content in headers(field).items():
        require((SIEVE / filename).read_text() == content, "cubic invariants for " + filename)
    for p, _ in field["curve_factors"]:
        require(fmpz(p).is_prime(), "bad-prime primality")


def verify_small_factors(field):
    from analytic import small_factors
    # Compute all residue degrees directly in the maximal order.
    _, b, c, d = field["cubic_polynomial_desc"]
    primes = [int(p) for p, _ in field["curve_factors"]]
    program = (f"f=x^3+({b})*x^2+({c})*x+({d});\n"
               f"n=nfinit([f,{primes}]);\n"
               'forprime(p=2,10000,F=idealprimedec(n,p);print(p," ",vecsort(vector(#F,i,F[i][4]))));\n'
               'quit;\n')
    result = run_checked([os.environ.get("GP", "gp"), "-fq", "-s", "128M"],
                         input=program, text=True, capture_output=True)
    require(not result.stderr.strip(), result.stderr)
    observed = {}
    for line in result.stdout.splitlines():
        p, vector = line.split(" ", 1)
        observed[int(p)] = json.loads(vector)
    require(observed == {p: sorted(degrees) for p, degrees in small_factors()},
            "all 1,229 local Euler factors through 10,000")
    print("All 1,229 small Euler factors agree with maximal-order decomposition.", flush=True)


def compiler_flags():
    return [os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-fopenmp"]


def accelerated_available():
    features = Path("/proc/cpuinfo")
    flags = features.read_text().lower() if features.exists() else ""
    return all(feature in flags for feature in ["avx512ifma", "avx512dq", "avx512f", "fma"])


def build_counters(work, portable):
    scalar = work / "scalar_counter"
    run_checked(compiler_flags() + [str(SIEVE / "frobenius.cpp"), "-o", str(scalar)])
    if portable or not accelerated_available():
        return scalar, scalar
    vector = work / "vector_counter"
    run_checked(compiler_flags()+["-march=native","-ffp-contract=off",str(SIEVE/"vector.cpp"),"-o",str(vector)])
    return scalar, vector


def recount(work, threads, portable):
    from analytic import partitions, limit_value
    scalar, fast = build_counters(work, portable)
    for first, key, stored in partitions(42):
        target = work/stored.name
        run_checked([str(scalar if first<2**27 else fast), str(first+1), str(limit_value(key)),
                     str(threads), str(target)])
        require(target.read_bytes()==stored.read_bytes(), "prime histogram "+stored.name)
    print("All six prime histograms regenerated and matched.", flush=True)


def points_check():
    from points import verify as check_points
    check_points()
    base = ROOT/"certificates/arithmetic"
    for left,right in [("curve.json","data/curve.json"),("independence_certificate.json",
                       "certificates/independence/reductions.json")]:
        require((base/left).read_bytes()==(ROOT/right).read_bytes(), "consistent published "+left)
    curve=json.loads((ROOT/"data/curve.json").read_text())
    require(curve["points"]==json.loads((ROOT/"data/rational_points.json").read_text()), "point table")
    return curve


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--points",action="store_true",help="standard-library point and independence checks only")
    mode.add_argument("--cached",action="store_true",help="replay arithmetic and analytic bounds with stored prime bins")
    mode.add_argument("--census-only",action="store_true",help="regenerate the complete prime classification")
    parser.add_argument("--portable",action="store_true",help="use only the scalar integer classifier")
    parser.add_argument("--threads",type=int,default=min(8,os.cpu_count() or 1))
    args=parser.parse_args()
    require(__debug__ and args.threads>=1, "positive thread count and normal Python required")
    curve=points_check()
    if args.points:
        return
    from analytic import BOUNDARY_CERTIFICATES, arb, ctx
    from final_bound import verify as analytic_bound
    claim=json.loads((ROOT/"certificates/upper_bound_certificate.json").read_text())
    field=json.loads((ROOT/"certificates/arithmetic/field_input.json").read_text())
    verify_cubic(field,curve)
    verify_small_factors(field)
    if not args.cached:
        with TemporaryDirectory() as temp:
            recount(Path(temp),args.threads,args.portable)
    if args.census_only:
        return
    from replay import run as algebraic_check
    quantum=algebraic_check(claim)
    cap,counts,*_,nb=analytic_bound(ROOT/"certificates/analytic_residue/weights.json",True)
    require(counts==claim["counts"] and nb==claim["boundary_values"], "finite sums")
    ref=json.loads((ROOT/"certificates/prime_classification/reference_counts.json").read_text())
    require(sum(counts)==ref[str(2**42)]-ref["10000"]==156661033004, "prime interval")
    ctx.prec=192
    require(cap < arb("27.209390") < 4*quantum, "strict class index below four")
    possible=[n for n in range(1,4) if n%2]
    require(possible==claim["class_index_options"] and (25,25,19,1)==
            tuple(claim[k] for k in ("rank","selmer_dimension","class_group_2_rank","sha_2_primary_order")),
            "conclusions of parity and Kummer exact sequences")
    print("Rank 25. Sel2 dimension 25. Class-group 2-rank 19. Sha[2-primary] trivial.")
    print("Used saved prime histograms." if args.cached else "Recomputed every prime histogram.")


if __name__=="__main__":
    main()
