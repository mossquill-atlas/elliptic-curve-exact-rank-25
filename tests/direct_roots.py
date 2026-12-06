#!/usr/bin/env python3
"""Compare the prime classifiers with direct roots on both defining cubics."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import random
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verify
from analytic import C, pr
from flint import fmpz, nmod_poly


def next_prime(seed):
    p = seed | 1
    while not fmpz(p).is_prime():
        p += 2
    return p


def compare(executable, primes, cubics):
    data = ''.join(str(p) + '\n' for p in primes)
    result = subprocess.run([str(executable)], input=data, capture_output=True, text=True, check=True)
    counts = list(map(int, result.stdout.split()))
    if len(counts) != len(primes):
        raise ValueError('wrong number of cases')
    cubics = [list(f) for f in cubics]
    for p, count in zip(primes, counts):
        if any(len(nmod_poly(f, p).roots()) != count for f in cubics):
            raise ArithmeticError(f'root count at {p}')
    return len(counts)


def main():
    field = json.loads((ROOT/'certificates/arithmetic/field_input.json').read_text())
    model = list(reversed(field['cubic_polynomial_desc']))
    with TemporaryDirectory() as directory:
        work = Path(directory)
        scalar, vector = verify.build_counters(work, False)
        probe = work/'probe'
        flags = verify.compiler_flags()
        verify.run_checked(flags + [str(verify.SIEVE/'probe.cpp'), '-o', str(probe)])
        rng = random.Random(387257)
        small = [p for p in pr(1000000) if p > 10000] + [3812077]
        for k in range(27,45):
            small.extend(next_prime(rng.randrange(2**k,2**(k+1))) for _ in range(256))
        print('scalar, both cubics', compare(probe, small, [C,model]), flush=True)
        rng = random.Random(387257)
        large = {3812077, 9053623219453, 18469746342923}
        for k in range(27,45):
            large.update(next_prime(rng.randrange(2**k,2**(k+1))) for _ in range(321))
        _, b, c, d = field['cubic_polynomial_desc']
        q = abs(-2*b**3 + 9*b*c - 27*d)
        for p,_ in fmpz(q).factor():
            if 2**27<int(p)<2**45:
                large.add(int(p))
        print('scalar, extended range',compare(probe, sorted(large), [C]),flush=True)
        if scalar != vector:
            packed = work/'vprobe'
            verify.run_checked(flags+['-march=native','-ffp-contract=off',
                str(verify.SIEVE/'vprobe.cpp'),'-o',str(packed)])
            print('vector, extended range',compare(packed, sorted(p for p in large if p>=2**27),[C]),flush=True)


if __name__ == '__main__':
    main()
