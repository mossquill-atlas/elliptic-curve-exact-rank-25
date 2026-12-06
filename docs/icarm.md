# Local ICARM verification

The request body is data/fiber25_ICARM.json. It contains the five Weierstrass coefficients, all 25 rational points in order and the bad rational primes, encoded as decimal or fractional strings. The original input and the published copy of the ordered points agree exactly.

The public TypeScript/WASM implementation at commit 045ca0e53e7a9319e1d1d82d4ae0bccf6be99767 gave binary matrix rank 25, torsion rank zero, 28 good primes and zero halvings. To reproduce from this repository with Node 24 and a separately downloaded upstream checkout in a sibling directory, run

```sh
git clone https://github.com/icarm/elliptic-rank.git ../icarm-public
git -C ../icarm-public checkout --detach 045ca0e53e7a9319e1d1d82d4ae0bccf6be99767
node --disable-warning=MODULE_TYPELESS_PACKAGE_JSON tests/icarm.mjs ../icarm-public data/fiber25_ICARM.json
```

The 6 December 2026 snapshot contained 8,785 curves and 567 rivals of lower bound at least 25. No curve in the snapshot had the same rational j-invariant. The public admission test gave naive-height place 143, Faltings-height place 149, conductor place 120 and absolute-discriminant place 150. The same-torsion placements agreed and there was no qualifying family. At rank 25 the admission threshold is ten. The local verifier result and the publisher's separate local application of the admission rule are in results. A live submission was never made. [Current schema and rules](https://elliptic-rank.icarm.cloud/api) · [Public code](https://github.com/icarm/elliptic-rank)

The authenticated submission endpoint certifies a lower rank bound. The API permits commentary with attribution to the submitting profile. It has no verified exact-rank field. A pseudonymous account could use its approved public handle for commentary if the service permits its login and stores the curve. External authentication and admission have not been tested. The endpoint was not contacted for submission.

To replay placement on a saved public board export, use the same upstream checkout and `node tests/icarm_placement.mjs ../icarm-public board.json results/icarm_local.json data/fiber25_ICARM.json`. The SHA-256 recorded in results/icarm_placement.json identifies the exact snapshot. The present board can change. The entire public database is outside this release.
