# Replay of the 7dd8cfd cross-audit

[Report](../../synthesis/rank1_diagonal_integrality_codex_audit.md) · [Questions](plan.md) · [Pinned source digests](snapshot.json)

Use Python 3.13 with assertions enabled and PARI/GP 2.19.1. Only the standard library is required. The GP executable path defaults to the existing local installation. Set `GP_EXE` to a different trusted installation if necessary. All commands below run in this directory. No Sage, elldata download, network request or Gemini code execution is needed.

```powershell
python -B check.py
```

This checks the saved receipts without repeating the arithmetic. For regeneration run the following in order. GP jobs are capped separately at 80 seconds. The first five computations do not require any peer files. The final comparison reads two JSON blobs as data and hashes all 21 target blobs from the local Git object database, using the pinned commit. It requires that commit locally.

```powershell
python -B produce.py
python -B theta.py
python -B local_replay.py
python -B precision.py
python -B secondary.py
python -B compare.py
python -B check.py
```

* `brandt.gp` builds the eigenspace by enumerating actual neighbours. `vertices.json` is the saved GP output per squarefree radicand magnitude and prime. The `root` entry contains prime, depth, chosen square root, ratio of the principal generator and transverse element in order coordinates. The `values` rows are 1-based ideal number, conductor exponent and values on increasing unit residues. `hecke` records prime, eigenvalue, remaining dimension and the first row. The GP routine checks the whole operator. PARI's choice of kernel sign and square root can be version dependent.
* `theta.py` gives `theta.json`. `measure` uses increasing exponents of X=1+T, while `theta` starts with the constant term in T. Each control key is the origin increment followed by the order flag (0 corrected, 1 printed). `bad` lists exponent indices failing projection at the maximum retained modulus. `fits` gives unit, translation, orientation. The CH table is public comparison data and never supplies a vertex. `secondary.py` selects the 433 order and gives `secondary.json` independently of the 389 vertices.
* `arithmetic.gp` and `local_replay.py` give `arithmetic.json`. Model rows list level, discriminant, j, sign, Tamagawa product, torsion order, rank bounds, PARI modular degree output, plus-projector denominator and central plus symbol. Twist rows give D, twisted minus-symbol sum, conductor, Tamagawa product, torsion, central value and quotient by the first period. Local rows list level, q, trace, group size, witness prime and trace, log valuations, logs divided by q to three places, unnormalised regulator valuation and normalised regulator to three places. Field rows record D, class number, prime class orders and twisted sum. Scan columns are inert, ramified, split principal and split nonprincipal. The two rows are ordinary and supersingular. Exceptions are E1 hits, cubic hits, first five irregular ordinary primes and supersingular primes.
* `precision.gp` and `precision.py` give `precision.txt`. Point index 0 is P and 1 is Q. Each diagnostic contains prime, point, trace and three triples (precisions 3, 12, 18). Triples give valuation, available absolute precision and formal parameter divided by q mod q. The code 999 means GP returned infinity at finite precision. It never certifies a deep logarithm.
* `comparison.json` contains all translated polynomials and the local involution predictions (v,w,C,k). `snapshot.json` hashes the exact target blobs including logs that use UTF-16. Only the audited peer files are in the manifest.

Development notes. A first precision scan accidentally retained exact zero coordinates and reached the 80 s timeout. The corrected version gives each coordinate its own explicit error term. A preliminary negative-control assertion that every opposite shift has nonzero linear term failed at 5, where both opposite-shift rows have zero linear term. The class relation fixes the sign instead. An intermediate reversed-order multiplier was missing a factor of the inverse unit root. The corrected algebra is checked against both primes in `compare.py`. For Table 1 see [CH p. 30](https://web.math.ucsb.edu/~castella/Kato-print.pdf#page=30), published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The numerical rows have been converted to ascending coefficient lists.
