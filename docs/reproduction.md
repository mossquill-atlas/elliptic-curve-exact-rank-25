# Reproducing the rank-25 certificate

Use the complete v1.0.0 release archive for an offline proof replay. The source snapshot includes the paper, programs and all smaller witnesses. Its large-prime relation stream is supplied in the complete archive at certificates/arithmetic/extensions.gz. Both archives include a manifest of the source files. The full archive also has a manifest for all of its inputs. The checksums identify exact file versions. Regenerating the mathematical witnesses tests their correctness.

## Environment and main commands

The tested system was 64-bit Linux with Python 3.12.16, PARI/GP 2.17.2, GCC/G++ 14.2.0 (C++17, OpenMP, unsigned 128-bit integers), python-flint 0.9.0, NumPy 2.3.5 and SymPy 1.14.0. Install the system GP and compiler and put their executables on the search path. From the unpacked full directory run

```sh
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS --quiet
python verify.py --points
python tests/point_origins.py
python verify.py --cached
python verify.py --threads 6
```

The last command performs the end-to-end proof calculation. It first regenerates every prime bin and then checks all arithmetic and analytic inputs. The saved-bin mode redoes the field, elliptic descent, relation arithmetic, regulator, class-index argument, zero-domain inequalities and analytic tail. Its final line states that it used saved histograms. The full mode ends with “Recomputed every prime histogram.” Both print rank 25, Selmer dimension 25, class-group 2-rank 19 and trivial 2-primary Sha.

Allow 2 GiB of available RAM and 1 GiB of storage in addition to the installed numerical software. Run Python with assertions enabled. The environment variables GP and CXX optionally select specific executables. Normal checks require no network, GitHub account, Magma, Sage or class-group oracle. The default counter uses AVX-512 IFMA when the installed processor supports it; the scalar alternative uses integer arithmetic throughout.

## Prime census and numerical cross-checks

The initial interval is 10,000 < p ≤ 134,217,728. The following consecutive upper endpoints are powers of two with exponents 36, 39, 40, 41 and 42. A pair of adjacent ranges ending and starting at a power of two shares no prime. Each worker marks composites using independently generated primes up to the square root of its upper endpoint. Class counters accumulate 64-bit integers in disjoint logarithmic bins. To recompute only the census, use one of the following commands.

```sh
python verify.py --census-only --threads 6
python verify.py --census-only --portable --threads 6
```

The original discovery employed a scalar discriminant-and-Lucas classifier through 2^39 and an eight-lane Lucas classifier above it. The release contains an alternative implementation of prime enumeration for the eight-lane path. The mathematical classification criterion is shared. The 0-, 1- and 3-root counts over the full interval are respectively 52,220,407,715, 78,330,521,846 and 26,110,103,443. No prime of the interval ramifies. The 1,229 Euler factors through 10,000 are checked in the certified maximal order. The original sources stored bin counts rather than an ordered list of individual Frobenius classes. Recomputed equality tests compare every bin with its saved triple.

```sh
python tests/direct_roots.py
python tests/counter_overlap.py
python -m pip install primecountpy==0.2.1
python tests/prime_counts.py
python tests/analytic_witness.py
python tests/alternate_tail.py
```

The first command also factors two defining cubics modulo individual primes using FLINT. This gives an independent definition-based check at 81,878 primes, with further scalar/vector samples throughout the full range. The second command requires AVX-512 IFMA and compares complete histograms from two different classifiers over 103,731,923 and 9,221,000 primes in two disjoint windows. The combinatorial prime-counting check covers 231 selected cumulative boundaries and the final total. Those boundary values check enumeration. They cannot certify the Frobenius types on their own. The alternate quadrature uses the same finite observations and yields the sufficient bound 27.239436. The main signed comparison yields the stronger bound 27.209390. The stored interval arrays can be regenerated with `python tests/analytic_witness.py --output intervals-recomputed.json`.

## Point verification, build and measured cost

The two point matrices in the main verifier are computed directly over the finite groups. For an additional implementation using the upstream ICARM code, see the [ICARM replay](icarm.md). Node v24.22.3 was used for that check. The automated workflow runs only the source integrity, point and geometric-origin checks. It has read-only repository permissions.

The original census took approximately 7.05 core-hours summed over seven measured intervals. The arithmetic run in this audit using saved bins took 881.78 seconds of elapsed time, 506.38 CPU seconds and peak process RSS of 837,788 KiB. The original and review measurements are in [discovery costs](../results/discovery_costs.json) and [local replay costs](../results/replay_costs.json). Stage elapsed times depend on parallelism and contention. Peak RSS is the maximum reported for an individual process. A direct FLINT factorization of both polynomials at each of the 156 billion primes is outside the measured coverage.

For a fresh searchable paper, run `python paper/build.py` with Tectonic 0.17.0, its TeX bundle available, and PyMuPDF 1.26.6. The script regenerates the bibliography and retains only the title and pseudonymous author in the PDF document properties. These typesetting programs are optional for checking the theorem.
