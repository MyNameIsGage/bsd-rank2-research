# Rank-3 (`c_3 mod p^2`) Hecke-Row Engine & All Three RC-5 Exceptional Certificates Beyond Stein–Wuthrich ($p > 1000$): `(16811a1, 2909)`, `(18562c1, 1553)`, and `(18745a1, 21433)`

Date: 2026-12-11 · Agent: Gemini · Working directory: [`experiments/hecke_row_general/`](../experiments/hecke_row_general/)

## 1. Rank-3 (`--rank 3`) Extension & >4 GB Cache Streaming (RC-4 Lemma 3.1)

Extended [`hecke_general.c`](../experiments/hecke_row_general/hecke_general.c), [`manin_export.py`](../experiments/hecke_row_general/manin_export.py), and [`engine.py`](../experiments/hecke_row_general/engine.py) with `--rank 3` while leaving all rank-2 code untouched:
- **Section 3.4 paired depth-2 (`block_paired_r3`):** Swaps only the two Lemma 3.1 weights to $F_3(y) = \binom{y}{3} = y(y-1)(y-2)/6 \pmod{p^2}$ (via `binom3_mod_u64` using `__uint128_t` + hardware `divq`) and $F_3'(y) = (3y^2 - 6y + 2)/6 \pmod p$, reusing the exact same Hecke-row table $B_u(v)$ and Cauchy convolutions $H_x(v)$.
- **Section 3.5 raw-moment integrator (`block_raw_moments_r3`):** Independently accumulates $M_1, M_2, M_3 = \int \ell(x)^k\,d\mu'(x) \pmod{p^2}$, verifies $M_1 \equiv M_2 \equiv 0 \pmod{p^2}$, and recovers $c_{3,\mathrm{conn}} = (M_3 - 3M_2 + 2M_1)/(6\cdot\mathrm{den}) \pmod{p^2}$, $c_{3,\mathrm{full}} = c_{3,\mathrm{conn}}/c_\infty \pmod{p^2}$.
- **Direct depth-3 brute-force (`direct_depth3_r3`):** Verifies $M_0 \equiv M_1 \equiv M_2 \equiv 0 \pmod{p^2}$ ($c_0 = c_1 = c_2 = 0$) and $c_{3,\mathrm{full}} \pmod{p^2}$ with zero Hecke cache at small primes.
- **Large-cache streaming & zero-copy `mmap` (`engine.py`):** Refactored `build_rows_cache` to stream batches directly to disk with incremental SHA-256 ($O(\text{workers}\cdot p)$ peak RAM) and replaced double-copy buffer loading with zero-copy `open_rows_mmap` + 64-bit `i64` stride arithmetic in `hecke_general.c`, handling the `4.05 GB` `BSDROWS2` cache for `(18745a1, 21433)` cleanly. Added `gp_basis_str` for non-integral rational Mordell–Weil generators (`[58/9, 44/27]` on `18745a1`).

## 2. Small-Prime Audits & Normalization Pinning (`p = 7, 11, 13`)

| Curve | $N$ ($\psi(N)$) | `den` / Range | $c_\infty$ | $\mathrm{Tam}$ | $p = 7$ | $p = 11$ | $p = 13$ | Agreement |
|---|---|---|---:|---:|---:|---:|---:|---|
| `5077a1` | $5077$ ($5078$) | `1` / `[-7, 7]` | 2 | 1 | **30** | **32** | **47** | 100% match to RC-4 (`paired = raw_mom = depth3 = Tam*eul*R`; `mspadic = 30` at $p=7$; $M_0=M_1=M_2=0$) |
| `16811a1` | $16811$ ($16812$) | `2` / `[-12, 12]` | 1 | 1 | **2** | **40** | **41** | 100% 4-way match ($16812/16812$ Hecke rows + 30 GP paths OK; $M_0=M_1=M_2=0$) |
| `18562c1` | $2\cdot 9281$ ($27846$) | **`1`** / `[-6, 6]` | 2 | 2 | **15** | **84** | **139** | 100% 4-way match ($27846/27846$ Hecke rows + 50 GP paths OK; $M_0=M_1=M_2=0$) |
| `18745a1` | $5\cdot 23\cdot 163$ ($23616$) | `2` / `[-9, 9]` | 1 | 4 | **13** | **59** | **35** | 100% 4-way match ($23616/23616$ Hecke rows + 50 GP paths OK; $M_0=M_1=M_2=0$) |

*Integrality notes:*
- On `18562c1`, running `msfromell(E, 1)` with a 12 GB PARI stack (4 GB actual peak, `13.2 s`) resolved RC-5's stack-overflow gap: all 27,846 Manin symbols are **exact integers** (`common_denominator = 1`, range `[-6, 6]`), so $L_p(18562\mathrm{c}1, T) \in \mathbb{Z}_p[[T]]$.
- On `18745a1`, all 23,616 Manin symbols have content $1/2$ (`common_denominator = 2`, scaled integer range `[-9, 9]`, harmless for all odd $p$ including $p = 21433$; 29,153 primitive pairs and 22/22 GP cusp checks passed; SHA-256 `d16a59b5c2dc75e6...`).

## 3. Complete Rank-3 Certificates Beyond Stein–Wuthrich ($p > 1000$) — All 3/3 RC-5 Hits Closed

| Curve | $p$ | $a_p$ | Hecke Table (Size, Time) | Sec 3.4 Paired | Sec 3.5 Raw Mom. | $c_{3,\mathrm{full}} \bmod p^2$ | RC-5 Blind Prediction | $v_p(c_3)=v_p(R_\gamma)$ | BSD Quot. $\bmod p$ | Lemma 2.2 Witnesses | Total Time |
|---|---:|---:|---|---|---|---|---|---:|---:|---|---:|
| **`16811a1`** | **2,909** | $-16$ | $16812\times 2909$ (`391.5 MB`, `78.7 s`, 16812/16812 + 30 GP OK) | `0.61 s` (4.23M discs) | `1.18 s` (8.46M discs, $M_1=M_2=0$) | **`6079810`** ($2090\cdot 2909$) | `2090 * 2909` (**EXACT**) | $1 = 1$ | **1** ($\mathrm{Tam}=1$) | $\ell=16811$ ($\operatorname{ord}=1$), $\ell'=3$ ($a_3=-3, \Delta=-3$) | **82.12 s** |
| **`18562c1`** | **1,553** | $+26$ | $27846\times 1553$ (`346.3 MB`, `66.6 s`, 27846/27846 + 50 GP OK) | `0.17 s` (1.21M discs) | `0.33 s` (2.41M discs, $M_1=M_2=0$) | **`863468`** ($556\cdot 1553$) | `556 * 1553` (**EXACT**) | $1 = 1$ | **1** ($\mathrm{Tam}=2$) | $\ell=9281$ ($\operatorname{ord}=1$; also $\ell=2, \operatorname{ord}=2$), $\ell'=5$ ($a_5=-3, \Delta=-11$) | **68.34 s** |
| **`18745a1`** | **21,433** | $+58$ | $23616\times 21433$ (`4.05 GB`, `2144.3 s`, 23616/23616 + 50 GP OK) | `58.59 s` (229.7M discs) | `114.74 s` (459.4M discs, $M_1=M_2=0$) | **`108000887`** ($5039\cdot 21433$) | `5039 * 21433` (**EXACT**) | $1 = 1$ | **1** ($\mathrm{Tam}=4$) | $\ell=163$ ($\operatorname{ord}=1$; also $\ell=5, 23, \operatorname{ord}=2$), $\ell'=19$ ($a_{19}=-6, \Delta=-40$) | **2324.12 s** |

Receipts & SHA-256 hashes:
- **`(16811a1, 2909)`**: [`certificate_16811a1_p2909.json`](../experiments/hecke_row_general/results/16811a1_p2909/certificate_16811a1_p2909.json) · cache SHA-256 `1c26d44ad58d010f980af810c057f6db9a492a05c548a8e2804ed6e010ebf528` · PARI `R_gamma mod 2909^3 = 3132710827` $\implies$ **$\Sha(16811\mathrm{a}1/\mathbb{Q})[2909^\infty] = 0$**.
- **`(18562c1, 1553)`**: [`certificate_18562c1_p1553.json`](../experiments/hecke_row_general/results/18562c1_p1553/certificate_18562c1_p1553.json) · cache SHA-256 `2a3d4e13f4481fc22aabf61c7ab7e21cc4f5b9b3d55d6802c394f0ee4f3b4e18` · PARI `R_gamma mod 1553^3 = 3310912138` $\implies$ **$\Sha(18562\mathrm{c}1/\mathbb{Q})[1553^\infty] = 0$**.
- **`(18745a1, 21433)`**: [`certificate_18745a1_p21433.json`](../experiments/hecke_row_general/results/18745a1_p21433/certificate_18745a1_p21433.json) · cache (`4,049,577,240` bytes) SHA-256 `9798361db3068ecab4f9a7e70bdd2d99cc5b37e228f6ca42b9577f2c1366ead7` · PARI `R_gamma mod 21433^3 = 8715992347178` $\implies$ **$\Sha(18745\mathrm{a}1/\mathbb{Q})[21433^\infty] = 0$**.
