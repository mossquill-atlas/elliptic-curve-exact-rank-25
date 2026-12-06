"""Compare complete scalar and vector histograms in two fixed prime intervals."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import verify

with TemporaryDirectory() as d:
    w=Path(d)
    a,b=verify.build_counters(w,False)
    if a==b:raise SystemExit("Requires an AVX-512 IFMA machine to compare both classifiers.")
    for lo,hi in [(2**27,2281701376),(2**42-2**28,2**42)]:
        for exe,out in [(a,w/"scalar"),(b,w/"vector")]:
            verify.run_checked([str(exe),str(lo+1),str(hi),"2",str(out)])
        if (w/"scalar").read_bytes()!=(w/"vector").read_bytes():raise ArithmeticError("classification mismatch")
        print("Complete matching scalar and vector histograms",lo,hi,flush=True)
