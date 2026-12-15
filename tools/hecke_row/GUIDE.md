# hecke_row · ordinary cyclotomic coefficients

Compute the coefficient of degree `r` modulo `p²` or `p³` on the trivial branch for an elliptic curve over Q. The generator is 1+p. Use an odd prime of good ordinary reduction. The reduced integrator, two symbol backends, GP checks and replay data are self-contained in this directory.

## Quick start

Use Python 3.10 or newer and PARI/GP. Tested with Python 3.13.16 and 64-bit GP 2.19.1. No Python packages or compiler are required. Put the GP executable on PATH, set `BSD_GP` to its full path, or pass `--gp`. Run from this directory or use the script's full path.

~~~text
python hecke_row.py 709a1 -p 7 --mod p2
python hecke_row.py 709a1 -p 7 --mod p3 --direct -o example.json
python hecke_row.py --replay example.json
python hecke_row.py 446.a1 -p 7 -r 2 --mod p3 --engine exact
python hecke_row.py "[0,0,0,-7,10]" -p 7 --mod p3 --json
python hecke_row.py 5077a1 -p 7 --mod p3
python hecke_row.py 234446a1 -p 7 --mod p2
~~~

The first call gives zero modulo 49. The second resolves 98 modulo 343, with a zero upper bound on the order valuation of 7-primary Sha. The third recomputes the certificate from its minimal model. The CLI does not require this repository's other experiments or a network connection for replay.

| Option | Meaning |
|---|---|
| `curve` or `--curve` | Cremona label, dotted LMFDB label, or five rational coefficients in Weierstrass order. Quote the vector. A fraction such as `-1/8` is accepted. |
| `-p`, `--prime` | Required odd prime. |
| `-r`, `--rank` | Default `auto` requires equal PARI rank bounds. A supplied nonnegative integer is a coefficient degree, including degrees at or above p. A rank mismatch excludes a Sha conclusion. |
| `--mod p2`, `--mod p3` | Two digits by default. |
| `--engine auto` | Use Fricke on a squarefree level with p-unit grid and frozen denominator at most 2500. Otherwise use exact symbols. This cutoff is a cost heuristic. |
| `--engine exact` | Full PARI plus-symbol space with sparse transported Hecke rows. Includes repeated prime factors in the conductor. |
| `--engine fricke` | Level-space-free Atkin–Lehner evaluations on squarefree levels with p-unit grid. |
| `--direct` | Also enumerate all units at frozen depth with independent PARI cusp evaluation. Requires the full symbol space even with Fricke. |
| `--stack-mb`, `--timeout` | Default GP stack 512 MiB, 80 seconds per GP process. Python table construction is outside that timeout. |
| `--json`, `--output PATH` | Print JSON, or write a certificate to a chosen file. `-o` and `--certificate` also select that file. Existing output is replaced. |
| `--replay PATH` | Run the embedded model, precision, degree, backend and direct-check choice again. Compares every JSON field, including the GP version. Use the same version for strict replay. |

### Curve names and data

[pari.py](pari.py) includes the worked examples. Other Cremona labels use PARI's optional [elldata](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellsearch). For general offline label support, point `--ecdata` or `ECDATA` at the [Cremona ecdata](https://github.com/JohnCremona/ecdata) checkout containing the relevant `allgens` and `alllabels` shards. Dotted labels require a real crosswalk. For example `446.a1` corresponds to `446d1`.

For a missing label without a local catalog, `--fetch-label` permits reading the corresponding public 10,000-conductor shard(s) by HTTPS, up to conductor 499,999 where available. It transmits the shard range, never model coefficients. No fetched code runs. A supplied local catalog takes precedence. The example data and optional remote lookup use [ecdata revision 6fedd3a](https://github.com/JohnCremona/ecdata/tree/6fedd3ab463a70e52061ebc0b04832ad19fd2e01) by John Cremona, [Artistic License 2.0](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/LICENSE). Models bypass label lookup altogether. The CLI clears rational denominators, minimizes the model and checks the conductor for named inputs.

## Reading a certificate

The JSON format is `hecke-row/1`. The embedded `request.degree` is −1 for auto. The top-level `degree` records the actual calculation. Curve metadata includes the minimal model, discriminant, factorization, real component count, trace, finite Tamagawa product and torsion order. The separate `image_witness` is [multiplicative prime, discriminant exponent, good prime, its trace, Frobenius discriminant]. An empty witness means this test did not establish surjectivity. The [mathematical specification](METHOD.md) explains the bound.

* **certified** means the checked valuation upper bound is zero. The program applies a conservative sufficient test with p ≥ 5, nonanomalous reduction, p-unit torsion and Tamagawa product, a surjectivity witness, established rank, p-saturated points, checked height precision, and a resolved leading coefficient. It withholds certification on a numerical BSD disagreement.
* **vanishing_modulus** means that the requested coefficient is zero at the current precision. This only supplies a lower bound on its valuation. It cannot establish nontrivial Sha.
* **inconclusive** reports a coefficient with unmet certification conditions or a positive upper bound. Inspect `conclusion.reasons`. Anomalous primes can still give a useful integral and numerical comparison.
* **unsupported** covers bad or supersingular reduction and a detected nonintegral plus symbol. Exit code 2 also covers malformed input and failed computation or replay. Normal completed numerical results return 0. Read the conclusion field to distinguish their mathematical status.

Vectors start at degree zero. `integral.coefficients` uses the full real period. `moments` uses the connected period. `from_stirling` must equal the coefficient vector. `lifted_functional` retains extra arithmetic digits for the factorial division. Only its reduction to the requested modulus is asserted to represent actual moments. In `bsd`, coordinates are numerator/denominator pairs. The two normalized unit fields carry three relative digits. The real BSD quotient gives a numerical Sha estimate on the computed points, with no claim of exact full Sha. A subgroup of nontrivial index away from p can change this quotient and the regulator by reciprocal squares. Saturation at p suffices for the valuation bound. When no comparison can be made, `bsd.available` is false. A disagreement is explicitly reported.

## Reproduction and costs

[Suite results](suite.json) index the [individual certificates](certificates/). Run `python -B suite.py` to compare every regenerated result with the archive. It also checks local label resolution, rational rescaling, tamper detection and invalid inputs. Run `python -B benchmark.py` to repeat the [time and memory comparison](BENCHMARK.md). Add `--write` only to regenerate the corresponding archives.

The exact path is useful when the level space fits memory. The Fricke path avoids that space but constructs a full final cusp grid during setup. Its quadratic cost in the frozen denominator can dominate at large p or degree. The suite omits full-space direct checks at levels 18,562 and 234,446. At both levels it checks the trace, reflection, Stirling maps, lower terms and the independent height product. There is no universal speedup or fixed resource guarantee.
