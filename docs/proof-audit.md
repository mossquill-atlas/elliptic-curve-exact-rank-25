# Referee's guide to the finite certificates

| Assertion | Witness or calculation | Implication |
|---|---|---|
| Fiber, points and torsion | data/curve.json, arithmetic fiber change, 25 exact substitutions, mod-2 and mod-3 matrices | 25 independent point classes, trivial rational torsion |
| Geometric provenance | certificates/independence/construction.json and tests/point_origins.py | 17 section formulas, 12 quadratic covers and 29 integral elliptic identities on this fiber |
| Maximal cubic order | complete prime factorization with proofs, GP nfinit and nfcertify, integral basis and signed valuations of (1,β) | genuine ordinary ideals and correct conductor |
| Local Selmer images | local Hilbert symbols, dyadic unit generators, 13 complete local image ranks, real signature (1,1) | every unramified class satisfies the elliptic conditions, and the valuation and dyadic ramification images are realized by known points |
| Unramified character restriction | 19 pivot Frobenius vectors, 6,782 supported binary relations among 6,801 small labels | the small-prime image in Cl/2 has dimension 19 |
| Ordinary relation lattice | 1,082 generators, 4,826 signed rows, three exact determinants with gcd 2^20, mod-2 and mod-4 ranks | presented group has invariant factors 2 repeated 18 times, followed by 4 |
| Saturation inside the actual class group | 40 auxiliary quadratic evaluations modulo signs; augmented S-unit rank 1,083 | the remaining lattice index is odd and divides 2^20, hence equals one |
| Fundamental regulator | positive Hecke endpoint on all 2,465 cells, 7,566,281 admitted prime ideals, compact unit with 6,843 factors | regulator index <12,076; residue-field power tests at every prime through 12,075 certify index one |
| Twenty half ideals | 20 exact squares in the cubic, 20 independent positive radicands, rank-one positive unit group | their span is J[2], with unique dependence on 2, 3, 5, 6, 11, 12, 13, 14, 19, 20 |
| Zero-free rectangle | S3 Artin induction and the Galois-closure Euler product; 16 positive polynomial coefficients; directed ball evaluations on 29 closed intervals | depth 19/20000 for 1/50 ≤ absolute ordinate ≤ 1/2 |
| Signed log comparison | 24 rational weights, five boundary pieces, exact Sturm counts and isolated roots | 23 finite endpoint or critical values plus established limits control the full remaining zero domain |
| Euler census | exact maximal-order factors for all 1,229 primes through 10,000; exhaustive splitting histograms above that cutoff | first coefficients through 2^42 included without a conjectural prime distribution |
| Infinite tail | Dusart, Theorem 5.2; signed interpolation; explicit infinite exponential tails | finite term <3.228612445; tail <0.073924144; bin and power errors <0.001025534 |
| Class index | unrounded ball sum yields κ < 27.209390; class number formula gives k₀ > 6.85871253248647 | n is 1, 2 or 3 and q ≤ 1 |
| Selmer parity and Sha | global root number −1, Dokchitser–Dokchitser over Q at p=2, perfect alternating Cassels–Tate form modulo divisibles | q is even. Thus rank 25, Sel₂ dimension 25, class 2-rank 19 and Sha[2-primary] = 0 |

The class number may be 1,048,576 or 3,145,728. An index of two would be compatible with the abstract subgroup type. For example, adjoining a direct factor of order two gives exactly that index. The analytic inequality alone cannot eliminate it. The parity theorem concerns the corank of the infinity-Selmer group. The elliptic Cassels–Tate argument in the paper compares that corank to the finite Selmer dimension even when a divisible part of Sha is present.

All primality checks used as mathematical inputs use deterministic sieves, proven primality routines, or explicit exact recomputation. Arb comparisons require strict separation of intervals. SHA-256 digests transport data. Their mathematical validation comes from the checker and from regeneration of prime classifications. The proof has a single specialization as its scope.
