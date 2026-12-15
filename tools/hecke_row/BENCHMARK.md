# Fresh-process benchmark

At p = 7 modulo 49, the CLI uses the batched Fricke rows. The control builds the full PARI plus space with `msfromell` and performs unpaired direct `mseval` sums at frozen depth, including the old symbol. Both runs include startup, rank and height work. Every coefficient through the rank must agree.

Windows AMD64, Python 3.13.16, GP 2.19.1. Median wall time over 3 launches per arm in alternating order. Memory is the highest peak resident set of either single process across the launches, in MiB. It is not a simultaneous process-tree measurement. The [measurements](benchmark.json) also give separate GP and Python peaks. Ratios above one favor the CLI.

| Curve | Rank | c_r | CLI ms | Direct ms | Direct/CLI | CLI MiB | Direct MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| 389a1 | 2 | 33 | 195.14 | 164.68 | 0.84× | 21.3 | 20.0 |
| 446d1 | 2 | 7 | 211.10 | 171.00 | 0.81× | 21.4 | 20.4 |
| 709a1 | 2 | 0 | 201.90 | 169.63 | 0.84× | 21.7 | 20.5 |
| 1873a1 | 2 | 38 | 222.23 | 204.15 | 0.92× | 22.2 | 47.3 |
| 5077a1 | 3 | 30 | 265.42 | 438.90 | 1.65× | 24.2 | 252.4 |
| 8699a1 | 2 | 18 | 284.36 | 1082.21 | 3.81× | 25.2 | 736.3 |

These figures concern the complete commands, including Python overhead. At low level GP can win. The Fricke path trades the level space for a grid quadratic in the final denominator. Do not extrapolate this small-prime comparison to large primes, p³, or the general non-squarefree backend.
