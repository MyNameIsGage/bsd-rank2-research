# Rank-4 Certificate: `234446a1` at `p = 157` (Season 2 Experiment 3B)

Self-contained numerical and arithmetic certificate proving

```text
Sha(234446a1 / Q)[157^infty] = 0
```

via the depth-3-to-depth-2 paired Hecke-row reduction theorem (`../proof.md`) and Kato / Stein--Wuthrich one-sided divisibility.

## Curve and Prime Parameters

- **Curve:** Cremona `234446a1`, minimal model `y^2 + xy = x^3 - x^2 - 79x + 289`
- **Invariants:** conductor `N = 234446 = 2 * 117223` (squarefree), `Delta_min = 468892 = 2^2 * 117223`, rank `r = 4`, trivial rational torsion, Tamagawa product `Tam = 2 * 1 = 2`, real component count `c_infty = 2`
- **Cremona basis:** `P_1 = (6, -1)`, `P_2 = (4, 3)`, `P_3 = (5, -2)`, `P_4 = (8, 7)`
- **Prime:** `p = 157` (`p^2 = 24649`), good ordinary (`a_157 = 9`), nonanomalous (`#E(F_157) = 149`), topological generator `gamma = 158`, unit root `alpha = 19163 (mod 157^2)`

## Verified Certificate Summary (mod `157^2 = 24649`)

| Quantity | Value mod `157^2` | `157`-adic Valuation / Notes |
| --- | --- | --- |
| Connected raw moments `M_0, M_1, M_2, M_3` | `0, 0, 0, 0` | Exact vanishing through order `3` |
| Fourth connected raw moment `M_4` | `9734` | `= 62 * 157` |
| Paired full-period constant | `10990` | From `12,246` parent pairs (`24,492` parents, `3,845,244` depth-3 units, `111,274` Hecke rows) |
| Paired correction term | `18997` | Depth-2 derivative correction |
| Fourth binomial coefficient `c_4` | `5338` | `= 34 * 157` (`v_157(c_4) = 1`); paired = raw = direct |
| Euler factor `eps_157 = (1 - alpha^-1)^2` | `19525` | Unit mod `157` |
| `p`-adic regulator `R_gamma` | `19939` | `= 127 * 157` (`v_157(R_gamma) = 1`) |
| BSD leading product `2 * eps_157 * R_gamma` | `5338` | `= 34 * 157`; exact match with `c_4` (ratio `1 mod 157`) |

Control checks at `p in {5, 7, 11, 13}` are also recorded in `certificate.json` (`c_4 = 11, 21, 24, 11` and `M_4 = 3, 28, 63, 21` mod `p^2`).

## Arithmetic Hypotheses (`hypotheses.md`, `arithmetic.gp`, `arithmetic.txt`)

1. **`157`-saturation of the Cremona basis:** Reduction determinant modulo `157` at the four auxiliary primes `q in {1429, 1867, 1901, 2467}` is `92 != 0 (mod 157)`.
2. **Galois surjectivity (`im(rho_{E,157}) = GL_2(F_157)`):** Witnessed by a transvection from inertia at `q = 117223` (`v_117223(Delta_min) = 1`) together with `Frob_11`, whose characteristic polynomial `X^2 + 6X + 11` has discriminant `-8`, a nonsquare modulo `157`.
3. **Zero slack:** Since `v_157(c_4) = v_157(R_gamma) = 1` with `Tam = 2` and `#E(Q)_tors = 1` both prime to `157`, Kato Theorem 17.4 and Stein--Wuthrich Theorems 6.1 and 7.3 yield `Sha(234446a1/Q)[157^infty] = 0`.

## Files and Verification

- `certificate.json`: Structured analytic and arithmetic outputs (including `p = 5, 7, 11, 13` controls).
- `parents.csv`, `rounding.csv`: Pairwise depth-2 parent data and rounding audit table.
- `manin.py`, `fast.c`, `run.py`: Modular-symbol / paired Hecke-row computation pipeline.
- `arithmetic.gp`, `arithmetic.txt`: PARI/GP script and transcript for `R_gamma`, `157`-saturation, and Galois surjectivity.
- `hypotheses.md`, `plan.md`: Complete hypothesis checklist and derivation plan.
- `verify.py`, `SHA256SUMS`: Independent reweighting verifier and SHA-256 manifest covering all `12` local bundle files and `10` parent-directory proof/kernel files (`22` files total).

To independently verify the reweighting identities and all `22` SHA-256 digests:

```bash
python -B verify.py
```
