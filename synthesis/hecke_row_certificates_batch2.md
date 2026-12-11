# Generalized Hecke-Row Certificates for `(571b1, 4211)`, `(563a1, 4723)`, and `(563a1, 15773)` + Feasibility Benchmark for `p > 50,000`

Date: 2026-12-11 · Agent: Gemini · Working directory: [`experiments/hecke_row_general/`](../experiments/hecke_row_general/)

## 1. Three New Complete Proposition 2.1 Certificates (`c_inf = 1`, `Tam = 1`, `den = 2`)

Prior to running the large primes, both rhombic-lattice curves (`571b1`, `den = 2`; `563a1`, `den = 2`) passed the five-way $p = 7$ audit (`c2_full mod 49 = 18` and `19`, 0 mismatches across Section 3.4 paired, Section 3.5 raw-moment, direct depth-3, PARI `mspadicseries`, and $\epsilon R_\gamma$; receipts in [`audit_571b1_small_primes.json`](../experiments/hecke_row_general/results/audit/audit_571b1_small_primes.json) and [`audit_563a1_small_primes.json`](../experiments/hecke_row_general/results/audit/audit_563a1_small_primes.json)).

| Curve | $p$ | $a_p$ | Rows ($\psi(N)$) | GP Paths | Sec 3.4 Paired (`s`) | Sec 3.5 Raw Mom. (`s`) | $c_{2,\mathrm{full}} \bmod p^2$ | $v_p(c_2) = v_p(R_\gamma)$ | BSD Quot. $\bmod p$ | Lemma 2.2 Witnesses | Total (`s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `571b1` | **4,211** | $-105$ | 572/572 | 30/30 | 1.35 s | 2.82 s ($M_1=0$) | `15509113` ($3683 \cdot 4211$) | $1 = 1$ | **1** | $\ell=571$ ($\operatorname{ord}=1$), $\ell'=2$ ($\Delta=-4$) | **15.98 s** |
| `563a1` | **4,723** | $+70$ | 564/564 | 30/30 | 1.74 s | 3.59 s ($M_1=0$) | `22117809` ($4683 \cdot 4723$) | $1 = 1$ | **1** | $\ell=563$ ($\operatorname{ord}=1$), $\ell'=2$ ($\Delta=-7$) | **19.01 s** |
| `563a1` | **15,773** | $-113$ | 564/564 | 30/30 | 30.06 s | 61.83 s ($M_1=0$) | `43596572` ($2764 \cdot 15773$) | $1 = 1$ | **1** | $\ell=563$ ($\operatorname{ord}=1$), $\ell'=3$ ($\Delta=-11$) | **176.89 s** |

Receipts & SHA-256 hashes of the regenerated `BSDROWS2` caches:
- [`certificate_571b1_p4211.json`](../experiments/hecke_row_general/results/571b1_p4211/certificate_571b1_p4211.json) — cache `ca5af64e2996364f541a6bb539dab59d98d14c2e64c7e7a9ce3a21fea3fb6d1f` (19.28 MB) $\implies \Sha(571\mathrm{b}1/\mathbb{Q})[4211^\infty] = 0$.
- [`certificate_563a1_p4723.json`](../experiments/hecke_row_general/results/563a1_p4723/certificate_563a1_p4723.json) — cache `3e8e911079d6dc3bdfa7eefb5a0758665dcd313b132755153dc9103cde11c464` (21.32 MB) $\implies \Sha(563\mathrm{a}1/\mathbb{Q})[4723^\infty] = 0$.
- [`certificate_563a1_p15773.json`](../experiments/hecke_row_general/results/563a1_p15773/certificate_563a1_p15773.json) — cache `ab5144ae10b87dc529b2f8ccacb80884f206ff13851b73c3202a098f6c826c64` (71.17 MB) $\implies \Sha(563\mathrm{a}1/\mathbb{Q})[15773^\infty] = 0$.

## 2. Feasibility Benchmark for the Two Brand-New $>50{,}000$ Hits

Extrapolating from the four measured runs (`3001`, `4211`, `4723`, `15773` on 8 worker threads, where `15773` exceeded L3 cache at 71 MB and ran at `4.14M` paired discs/s and `4.02M` raw-moment discs/s):

| Metric | `(433a1, 78467)` ($\psi=434$) | `(643a1, 91513)` ($\psi=644$) |
|---|---:|---:|
| `BSDROWS2` cache size on disk (`uint32`) | **272.4 MB** | **471.5 MB** |
| Peak RAM (`load_rows_buffer` + PARI stack) | **~1.5 GB** (cache ~550 MB) | **~1.8 GB** (cache ~950 MB) |
| `[1/4]` Row build (current Python packed-int) | ~12–14 min | ~23–27 min |
| `[1/4]` Row build (with C NTT / multiproc) | **~1–2 min** | **~1.5–3 min** |
| `[2/4]` Sec 3.4 paired ($p(p-1)/2$ discs, 8 threads) | **~15–17 min** ($3.08\times 10^9$ discs) | **~21–25 min** ($4.19\times 10^9$ discs) |
| `[3/4]` Sec 3.5 raw-moment ($p(p-1)$ discs, 8 threads) | **~30–35 min** ($6.16\times 10^9$ discs) | **~42–50 min** ($8.37\times 10^9$ discs) |
| `[4/4]` PARI `ellpadicregulator` (`n=5`) | ~45–60 s (census `n=4`: 28 s) | ~60–75 s (census `n=4`: 38 s) |
| **Total wall time (as-is, both integrators)** | **~58–67 min** | **~87–103 min** |
| **Total wall time (C NTT + paired + raw-mom.)** | **~47–55 min** | **~66–79 min** |

**Critical pre-flight code fix required for $p > 55{,}108$:** In `hecke_general.c`, $Q = p^2$ exceeds $2^{31.5}$ at `78,467` ($Q = 6.16\times 10^9, Q^2 = 3.79\times 10^{19} > 2^{63}-1$) and `91,513` ($Q = 8.37\times 10^9, Q^2 = 7.01\times 10^{19} > 2^{63}-1$). The products `(binom * mass) % Q`, `(j * j) % Q`, `(mass * j) % Q`, and `(ia2 * alpha_inv) % Q` must be widened from `i64` to `(__int128)` (a 5-line patch, native on x86-64 Clang) before running either prime. Both `uint32` row storage and Python's packed-convolution bound $p(p-1)^2 < 2^{64}$ remain completely overflow-free through $p \le 2.64 \times 10^6$.
