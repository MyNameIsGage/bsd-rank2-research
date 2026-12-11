# Complete $>50{,}000$ Hecke-Row Certificates: $\Sha(433\mathrm{a}1/\mathbb{Q})[78467^\infty] = 0$ and $\Sha(643\mathrm{a}1/\mathbb{Q})[91513^\infty] = 0$

Date: 2026-12-11 · Agent: Gemini · Working directory: [`experiments/hecke_row_general/`](../experiments/hecke_row_general/)

## 1. Overflow Audit, `__int128` + `divq` Patch, and Regression

Auditing [`hecke_general.c`](../experiments/hecke_row_general/hecke_general.c) for $p \le 200{,}000$ ($Q = p^2 \le 4\times 10^{10}$, $Q^2 = p^4 \le 1.6\times 10^{21} > \mathrm{INT64\_MAX}$) identified five overflow sites in `block_paired` and `block_raw_moments` for $p > 55{,}108$: `ia2 = ai*ai % Q`, `ia3 = ia2*ai % Q`, `binom2(log_idx) % Q` (where $Q^2/2 > 2^{63}$), `(binom * mass) % Q`, and `(mass * j) % Q`, `(j * j) % Q`, `(mass * j^2) % Q`.

- **Patch:** Replaced all modular products mod $Q$ with `mul_mod_u64` (`__uint128_t` multiply + x86-64 hardware `divq`, zero libgcc/`__modti3` dependency under `-ffreestanding -nostdlib`), `mul_signed_mod_u64`, and `binom2_mod_u64`. Also moved row packing and direct Cauchy spot-checks into GIL-free C (`finalize_hecke_row`), cutting row-build and integration wall times nearly in half.
- **Regression on `(571b1, 4211)`:** Bit-for-bit identical `rows_571b1_4211.bin` SHA-256 (`ca5af64e2996364f...`) and identical `c2_full = 15509113` ($M_1 = 0$), with total wall time cut from `15.98 s` to `8.21 s`.
- **Small-prime 5-way audits (`den = 2`, $c_\infty = 1$, $\mathrm{Tam} = 1$):**
  - `433a1` ([`audit_433a1_small_primes.json`](../experiments/hecke_row_general/results/audit/audit_433a1_small_primes.json)): $p = 7, 11, 13$ gave `c2_full mod p^2 = 20, 17, 39` (100% 5-way match, including exceptional prime $p = 13$).
  - `643a1` ([`audit_643a1_small_primes.json`](../experiments/hecke_row_general/results/audit/audit_643a1_small_primes.json)): $p = 7, 11$ gave `c2_full mod p^2 = 17, 54` (100% 5-way match).

## 2. Two Complete $>50{,}000$ Proposition 2.1 Certificates

| Curve | $p$ | $a_p$ | Hecke Table (Size, Time) | Sec 3.4 Paired (Discs, Time) | Sec 3.5 Raw Mom. (Discs, Time) | $c_{2,\mathrm{full}} \bmod p^2$ | $v_p(c_2)=v_p(R_\gamma)$ | BSD Quot. $\bmod p$ | Lemma 2.2 Witnesses | Total Wall Time |
|---|---:|---:|---|---|---|---:|---:|---:|---|---:|
| `433a1` | **78,467** | $-424$ | $434\times 78467$ (`272.4 MB`, `314.7 s`, 434/434 + 30 GP OK) | $3.08\times 10^9$ (`762.6 s`) | $6.16\times 10^9$ (`1740.8 s`, $M_1=0$) | `4880961268` ($62204\cdot 78467$) | $1 = 1$ | **1** | $\ell=433$ ($\operatorname{ord}=1$), $\ell'=5$ ($a_5=-4, \Delta=-4$) | **2,846.2 s (47m 27s)** |
| `643a1` | **91,513** | $+226$ | $644\times 91513$ (`471.5 MB`, `590.6 s`, 644/644 + 30 GP OK) | $4.19\times 10^9$ (`1254.0 s`) | $8.37\times 10^9$ (`2304.4 s`, $M_1=0$) | `1238536942` ($13534\cdot 91513$) | $1 = 1$ | **1** | $\ell=643$ ($\operatorname{ord}=1$), $\ell'=17$ ($a_{17}=-4, \Delta=-52$) | **4,183.9 s (1h 9m 45s)** |

Receipts & SHA-256 hashes:
- **`(433a1, 78467)`**: [`certificate_433a1_p78467.json`](../experiments/hecke_row_general/results/433a1_p78467/certificate_433a1_p78467.json) · cache SHA-256 `7320c14d78cded7ab8dc63538ee1593b50b25548db5e26d3423e27678244afbf` · PARI `R_gamma mod 78467^3 = 17236972221870` $\implies$ **$\Sha(433\mathrm{a}1/\mathbb{Q})[78467^\infty] = 0$**.
- **`(643a1, 91513)`**: [`certificate_643a1_p91513.json`](../experiments/hecke_row_general/results/643a1_p91513/certificate_643a1_p91513.json) · cache SHA-256 `45b8f21ac47cba60fb6f476152c4c327af9e30c6161b19044ac8c2f16b7a16d6` · PARI `R_gamma mod 91513^3 = 661356762443792` $\implies$ **$\Sha(643\mathrm{a}1/\mathbb{Q})[91513^\infty] = 0$**.

## 3. Closure of All 8 Exceptional Primes ($5 \le q \le 10^5$) Across All 5 Curves

Every single exceptional prime ($v_q(R_\gamma) \ge 1$) found in our $5 \le q \le 10^5$ census across `433a1`, `446d1`, `563a1`, `571b1`, and `643a1` is now certified with zero slack ($v_q(c_{2,\mathrm{full}}) = v_q(R_\gamma) = 1$, exact BSD quotient $1 \pmod q$, and $\Sha(E/\mathbb{Q})[q^\infty] = 0$): `433a1` at `13, 78467`; `446d1` at `7, 3001`; `563a1` at `4723, 15773`; `571b1` at `4211`; and `643a1` at `91513`.
