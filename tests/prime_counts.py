"""Compare selected cumulative bin boundaries to primecount, an independent prime-counting library."""
from bisect import bisect_right
from itertools import accumulate
from pathlib import Path
import json
import os
from primecountpy import prime_pi
ROOT=Path(__file__).resolve().parents[1]/"certificates/prime_classification"


def main():
    counts={}
    for end in (27,36,39,40,41,42):
        for row in (ROOT/f"bins{end}").read_text().splitlines():
            idx,a,b,c=map(int,row.split())
            k,j=divmod(idx,4096)
            high=2**k+(j+1)*2**(k-12)
            if high in counts: raise ArithmeticError("bin counted twice")
            counts[high]=a+b+c
    ends=sorted(counts)
    cumulative=[0]+list(accumulate(counts[h] for h in ends))
    reference=json.loads((ROOT/"reference_counts.json").read_text())
    targets=set(map(int,reference))
    for k in range(13,42):
        for j in (0,257,731,1337,2048,2879,3371,4001):
            n=(2**k)+(j<<(k-12))
            if n>10000:targets.add(n)
    for t in sorted(targets):
        actual=int(prime_pi(t))
        predicted=1229+cumulative[bisect_right(ends,t)]
        if predicted!=actual or (str(t) in reference and actual!=reference[str(t)]):
            raise ArithmeticError("independent prime count at "+str(t))
    print(f"{len(targets)} cumulative counts agree with primecount, including pi(2^42)=156661034233.")


if __name__=="__main__":main()
