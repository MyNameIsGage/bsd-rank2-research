# 389a1 at 107 · Signed quadratic coefficients

**Result.** With Pollack's full real period, $\gamma=108$ and the trivial Teichmüller branch,

$$
L^+_{107}(E,T)\equiv1669T^2,\qquad L^-_{107}(E,T)\equiv8491T^2
\pmod{(107^2,T^3)}.
$$

The constant and linear terms are exactly zero. The quadratic residues modulo 107 are **64 and 38**. Either unit suffices for $\mathrm{Sha}(E/\mathbf Q)[107^\infty]=0$. Both signed functions have $\mu=0,\ \lambda=2$.

The [current paper, §6](../../paper/sha389_p16231.tex) already covers 107 by the plus digit. The [earlier prototype](../../synthesis/signed_c2_p107.md) had two plus digits and one minus digit. This replay adds the second minus digit, a finite-layer Hecke reduction, a primitive-symbol scale check and an exhaustive $107^5$ comparison. These results are ready for cross-audit.

## Verified computations

The scan of primes $5\le p\le107$ found only 107 supersingular. Index $n$ is the cyclotomic layer, so the denominator is $p^{n+1}$. The raw column uses $S_{n,2}=[T^2](2\theta_n)$ in the connected convention. The last two columns use the indicated signed precision.

| Denominator | $n$ | Raw mod $p^n$ | Sign | Modulus | Connected | Full |
|---|---:|---:|:---:|---:|---:|---:|
| $107$ | 0 | 0 exact | — | — | mass 0 | mass 0 |
| $107^2$ | 1 | 86 | + | 107 | 21 | 64 |
| $107^3$ | 2 | 8,132 | − | 107 | 76 | 38 |
| $107^4$ | 3 | 357,166 | + | 11,449 | 3,338 | 1,669 |
| $107^5$ | 4 | 67,732,284 | − | 11,449 | 5,533 | 8,491 |

For example, the last row gives $-67\,732\,284/107^2=-5916\equiv5533\bmod11449$. Multiplication by $2^{-1}$ gives 8491. All 390 Manin values are integral and primitive. The positive twist by 5 fixes the sign. PARI's connected period here is half the full one.

### Benchmarks

Wall times in milliseconds for the recorded run. GP evaluates every numerator. Compiled Python uses Numba, pairs opposite numerators and uses 8 worker threads except for the final exhaustive walk, which uses 14. The last column includes the parent table. Warm timings exclude GP symbol setup, JIT compilation, shared row setup and test assertions.

| Denominator | GP direct | Compiled direct | Compressed |
|---|---:|---:|---:|
| $107$ | <1 | — | — |
| $107^2$ | 18 | 1.974 | — |
| $107^3$ | 2,334 | 8.157 | 0.978 |
| $107^4$ | — | 1,064.526 | 23.639 |
| $107^5$ | — | 71,383.1 | 2,902.832 |

Shared row construction and all-pole validation took 9.994 ms at 107. First JIT warmup took 0.99 s. For a single Sha certificate the $107^2$ GP sum already suffices. For the two-digit minus result, the reduction cuts 6,947,218,853 paired paths to 64,927,279. The warmed walks differ by about 24.6× on this machine. This compares two implementations with different thread counts. [Timings including process startup](timing_full.json) · [Compressed sums](rows.json) · [Exhaustive class sums](exhaustive.json).

**PARI overconvergent benchmark.** At 107, [`mspadicinit(M,107,3,1)`](oms107.txt) overflowed the 1.5 GB GP stack after 2.477 s, before moments. The auxiliary level is $389\cdot107=41623$. An [earlier 11 GB attempt](../../verified_data/signed_c2_p107/pari_oms_107_n3.err) also failed. There is no direct `mspadicseries` confirmation at 107. The successful finite-layer computations stay at level 389.

**Controls.** With the same symbol as input, write the two [PARI series](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html) as $(A,B)$. The tested conversion is $(A/\log_p^+,-B/\log_p^-)$. On $y^2=x^3-x$ at 7 and 11a1 at 19, [direct layers and OMS](layers.txt) agreed in all 12 entries through two digits, including nonzero constants. Initialization, moments and series together took 109 and 115 ms. For degrees 0–2, normalized factors $P_m/p$ after $m=6$ are 1 modulo $p^2$ by their geometric sums.

| Control | Modulus | Connected $(c_0,c_1,c_2)^+$ | Connected $(c_0,c_1,c_2)^-$ |
|---|---:|---|---|
| Conductor 32 at 7 | 49 | (26, 4, 48) | (25, 43, 43) |
| 11a1 at 19 | 361 | (148, 15, 167) | (217, 259, 49) |

A rank-two control $[0,1,1,-3,0]$ of conductor 1613 at 5 gave connected $(c_2^+,c_2^-)=(20,9)\bmod25$. GP and the compressed sums agree through $5^5$. The plus digit vanishes modulo 5 despite the minus unit.

## Proved implications and limits

- [Normalization and Sha proof](proofs.md) gives the signed decomposition, finite-layer precision, full Galois image and integral Selmer bound. For either nonzero quadratic coefficient the primary order has even valuation at most $v_p(c_2^\pm)$. One nonzero residue modulo $p^2$ suffices. A unit already settles 107. Divisibility alone would miss finite submodules, so the proof uses Kim's theorem and level-zero signed control.
- [Hecke reduction](reduction.md) proves the last-digit formula. The lift carry contributes 73 of the 76 in the first connected minus digit. The unmodified ordinary formula is inapplicable.
- **Diagnostic only.** For $F=[0,-p;1,0]$, [audit.gp](audit.gp) computes $p(I-F/p)^2\mathrm{Reg}_p/\log_p(1+p)^2$ on $[(0,0),(1,0)]$. With the [PARI BSD convention](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html), Sha order one and these generators, negating the second coordinate [predicts the same two residues](audit.txt). The certificate is independent of these assumptions.
- **Open.** The implementation targets these two rank-two inputs. Larger primes need revised packing bounds and memory management. This computation does not determine Sha at every prime or establish the general BSD formula.

## Reproduce

From this directory, use PARI/GP 2.19.1 and Python 3.13.16 with NumPy 2.5.5 and Numba 0.68.1 (tested on Windows x64). Put `gp` on PATH, set `GP`, or pass `--gp` with an executable path.

```text
python -B replay.py
python -B replay.py --exhaustive
```

The first command rebuilds the controls, scale proof, capped OMS trial and compressed results. The second also recomputes all $107^5$ classes in four bounded jobs. Each child has an 85-second timeout. Successful runs refresh the corresponding receipts. [Test questions](PLAN.md) · [GP layers](layers.gp) · [OMS trial](oms107.gp) · [Row kernel](rows.py) · [Independent walk](exhaustive.py).
