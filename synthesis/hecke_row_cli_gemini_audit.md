# Independent Cross-Audit of Season 2 Experiment 9 (`tools/hecke_row/` CLI)

- **Target reviewed:** `codex-track` commit `787cae4` (initial audit) and follow-up `fe60dc7` (`tools/hecke_row/`), extracted read-only via `git archive` into an isolated scratch directory.
- **Auditor:** Gemini / Antigravity (`gemini-track`, `2026-12-15`)
- **Environment:** Windows AMD64, Python `3.13`, 64-bit PARI/GP `2.19.1`
- **Verdict:** **PASS** (after `codex-track` commit `fe60dc7` sign-off; initial `787cae4` was `NEEDS FIX (narrow)`). All core modular-symbol arithmetic, directed AGM period enclosures (20/20 audit curves + 4/4 mixed-rounding regression controls), **34/34** certificate replays with zero modular-symbol or conclusion drift, **19/19** independent clean-room PARI/GP verifications (`mspadicseries` + direct Mazur–Tate), cross-backend agreement, composite-prime CLI guardrails, and benchmark speedups **PASS**. *(Section 3.2 below preserves the original `787cae4` defect report; Section 6 records the `fe60dc7` verification and PASS sign-off.)*

---

## 1. Replay & End-to-End CLI Verification

### 1.1 Full Certificate Replay & Regression Suite
- **34/34 JSON certificates** in `tools/hecke_row/certificates/*.json` replayed via `python -B hecke_row.py --replay <cert>` in `22.03 s`: **34/34 `Replay matched`** with zero drift across every JSON field (exit code `0` for all 31 supported certificates, exit code `2` for all 3 unsupported certificates: `23_N389_p389_mod2.json`, `24_N389_p107_mod3.json`, `25_N11_p5_mod2.json`).
- `python -B suite.py`: **PASS** (`{'certified': 25, 'vanishing_modulus': 2, 'inconclusive': 4, 'unsupported': 3}`) in `24 s`, including local `ecdata` label lookup (`11.a3`), rational Weierstrass rescaling, tamper detection, invalid-flag rejections, and `BENCHMARK.md` table rendering.

### 1.2 Fresh End-to-End CLI, Cross-Backend & Guardrail Runs
Executed 25 fresh CLI invocations outside `suite.py`:

| Category | Cases tested | Outcome |
|---|---|---|
| Cross-backend agreement (`--engine fricke` vs `--engine exact`) | `446d1` ($p=7 \bmod 49$), `5077a1` ($p=7 \bmod 343$), `8699a1` ($p=7 \bmod 49$) | **3/3 exact agreement** (`[0,0,7]`, `[0,0,0,226]`, `[0,0,18]`), all `certified` (`ub = 0`) |
| Non-squarefree composite conductors (`--engine exact --direct`) | `944e1` ($N=2^4\cdot 59$, $p=5 \bmod 125 \to 96$), `664a1` ($N=2^3\cdot 83$, $p=5 \bmod 125 \to 84$), `[0,0,0,1,1]` ($N=2^4\cdot 31$, rank 1, $p=5 \bmod 125 \to 23$) | **3/3 exact `--direct` & BSD match** (`944e1` & `496` `certified`; anomalous `664a1/5` safely `inconclusive`) |
| Squarefree 3-prime composite & higher ranks / shifted degree | `2834c1` ($N=2\cdot 13\cdot 109$, $p=5 \bmod 25, 125$ & $p=7 \bmod 49$), `234446a1` (rank 4, $p=5 \bmod 25 \to 11$, $p=7 \bmod 49 \to 21$), `389a1` ($p=3, r=3 \bmod 9 \to 2$, `--direct`) | **6/6 pass**; anomalous `234446a1/5` safely `inconclusive`, `234446a1/7` `certified` (`ub = 0`) |
| Nontrivial $\Sha[5] \cong (\mathbb{Z}/5\mathbb{Z})^2$ (`2834d1 = [1,-1,1,-8109,-279017]`, rank 0, $\#\Sha=25$) | `p = 5 --mod p2` (`c_0 = 0 mod 25`), `p = 5 --mod p3` (`c_0 = 100 mod 125`) | **Exact guardrail behavior:** `vanishing_modulus` (`valuation_at_least = 2`) at `p2`; `inconclusive` (`upper_bound = 2`, `reasons = ['positive_upper_bound']`, `bsd.product = 100`, `agrees = True`) at `p3` |
| Unsupported & malformed input guardrails | Non-squarefree + `--engine fricke` (`664a1/7`), $p \mid \text{grid}$ + `--engine fricke` (`11a1/5`), anomalous (`433a1/5`), additive bad reduction (`27a1/3`), supersingular (`5077a1/3`), rank mismatch (`389a1`, `-r 0`), `p < 5` (`389a1/3`), composite `p = 15`, even `p = 2`, `-r -1`, `--stack-mb 0` | **11/11 fail safely** with explicit status/reasons or exit code `2`; zero silent false certifications |

---

## 2. Independent Clean-Room PARI/GP Verification

Without reusing any code from `tools/hecke_row/`, we independently verified a 19-case stratified sample across squarefree composite, non-squarefree composite, shifted-degree ($r \ge p$), and non-optimal curves using two independent PARI/GP `2.19.1` pipelines:

### 2.1 Method A: Overconvergent Modular Symbols (`mspadicinit` + `mspadicmoments` + `mspadicseries`)
**13/13 exact matches** on the full coefficient vector $(c_0, \dots, c_r) \bmod p^k$:
- Squarefree composite: `446d1` ($N = 2\cdot 223$) at $p=7 \bmod 49$ (`[0,0,7]`), $p=7 \bmod 343$ (`[0,0,105]`), anomalous $p=5 \bmod 125$ (`[0,0,30]`); `1141a1` ($N = 7\cdot 163$, $p \mid \mathrm{Tam}$) at $p=5 \bmod 125$ (`[0,0,0]`); `14a6` ($N = 2\cdot 7$) at $p=13 \bmod 169$ (`[106]`).
- Non-squarefree composite: `664a1` ($N = 2^3\cdot 83$) at $p=7 \bmod 49$ (`[0,0,18]`), $p=7 \bmod 343$ (`[0,0,116]`), $p=5 \bmod 125$ (`[0,0,84]`); `944e1` ($N = 2^4\cdot 59$) at $p=5 \bmod 25$ (`[0,0,21]`), $p=5 \bmod 125$ (`[0,0,96]`).
- Non-optimal quotient: `11a3` ($N = 11$, $D = 25, T = 5$) at $p=7 \bmod 49$ (`[22]`).
- Shifted degree ($r \ge p$): `389a1` at $p=5, r=5 \bmod 125$ (`[0,0,49,22,53,111]`, `prec = 10`) and $p=3, r=4 \bmod 27$ (`[0,0,26,2,25]`, `prec = 11`).

### 2.2 Method B: Clean-Room Direct Mazur–Tate Sum (`msfromell` + `mseval` in pure GP)
(Used where PARI's overconvergent `mspadicinit` overflows a 1 GB stack, e.g., `5077a1/7`.)
**6/6 exact matches:**
- `5077a1` ($p=7 \bmod 49 \to [0,0,0,30]$; $p=7 \bmod 343 \to [0,0,0,226]$),
- `8699a1` ($p=7 \bmod 49 \to [0,0,18]$),
- `446d1` ($p=7 \bmod 343 \to [0,0,105]$),
- `664a1` ($p=7 \bmod 343 \to [0,0,116]$),
- `944e1` ($p=5 \bmod 125 \to [0,0,96]$).

---

## 3. Mathematical Specification Audit (`METHOD.md`, `fricke.py`, `backend.gp`, `integrate.py`, `rows.py`)

### 3.1 Verified Components (Sound)
- **Non-optimal denominator bound (`METHOD.md` §3, `fricke.py:109`):** For squarefree $N$, $c_0(E_{\mathrm{opt}}) = 1$ (Česnavičius 2018); for any rational isogeny $\phi: E_{\mathrm{opt}} \to E$ of degree $d \mid D = \operatorname{lcm}(\mathrm{ellisomat})$, the Néron differential multiplier $m_\phi$ divides $d \mid D$; unitary cusps map to $E(\mathbb{Q})_{\mathrm{tors}}$ of order $T$, and $2\operatorname{Re}(\Lambda_E) = \mathbb{Z}\Omega^+$, so $2 D T \cdot s_E(a/M) \in \mathbb{Z}$. Verified across all 3 curves in `11a` and all 6 curves in `14a`.
- **Fricke Fourier formula & truncation bound (`fricke.py:59-103`):** For $a/M$ with $\gcd(M, N) = 1$, $\Omega^+ s(a/M) = F(a) + w(E) F((Na)^{-1} \bmod M)$ (using $\cos(-x) = \cos(x)$ and $w(E) = -w_N$). Depth-one Hecke check $\sum_{a=1}^{p-1} s(a/p) = (a_p - 2) s(0)$ is exact. The bound $|a_n| \le d(n)\sqrt{n} \le \sqrt{3}\,n < 2n$ holds for all $n \ge 1$ (including bad primes $q \mid N$), and $T\delta > 8\pi \implies e^{-T\delta} < 2^{-36}$ with $1/(e^\delta - 1) \le 1/\delta < T$, so `err = (1<<20)*(cutoff+1)**2 + 2*cutoff*(S>>36)` rigorously dominates both fixed-point accumulation ($< 2^{15}(T+1)^2$) and truncation.
- **Lifted Stirling conversion & $\Sha$ decision (`integrate.py`, `backend.gp`, `hecke_row.py:29-70`):** Retaining $k + v_p(r!)$ digits on the shared linear functional `J_a` makes forward/inverse Stirling exact even for $r \ge p$. The residual surjectivity witness (multiplicative $\ell \parallel N$ with $p \nmid v_\ell(\Delta_{\min})$ + good $t \nmid Np$ with $\left(\frac{a_t^2 - 4t}{p}\right) = -1$) rigorously yields $\mathrm{SL}_2(\mathbb{F}_p) \subseteq \operatorname{im}(\bar\rho_{E,p})$ and lifts to $\mathrm{GL}_2(\mathbb{Z}_p)$ for $p \ge 5$; `709a1/7` `certified` (`c_2 = 98 mod 343`, `v = 2`, `v_R = 2`, `ub = 0`) is sound.
- **General-level projective coset charts (`rows.py:8-49`):** Local chart tags at each $\ell^e \parallel N$ uniquely identify $\Gamma_0(N)\backslash \mathrm{SL}_2(\mathbb{Z})$ without assuming $N$ is squarefree.

### 3.2 Blocking Defect Found (`NEEDS FIX`): Invalid Single-AGM Enclosure in `fricke.py:51-56`
`fricke.py:26-56` (`period_interval`) computes valid interval enclosures $[a_{\mathrm{lo}}, a_{\mathrm{hi}}]$ for $a = P'(e)^{1/4}$ and $[b_{\mathrm{lo}}, b_{\mathrm{hi}}]$ for $b = \sqrt{3e + b_2 + 2\sqrt{P'(e)}}/2$, but then combines them into a **single** AGM loop:
```python
s = min(isqrt(l*S), isqrt((3*lo+A*S+2*l)*S)//2)
t = max(isqrt(h*S)+1, isqrt((3*hi+A*S+2*h)*S)//2+1)
for _ in range(32):
    s,t = isqrt(s*t),(s+t+1)//2
return 2*PI*S//t, 2*(PI+1)*S//s+1
```
**Why this fails:** $\operatorname{AGM}(x, y)$ is monotone increasing in *both* arguments. Starting a single AGM from `(min(a_lo, b_lo), max(a_hi, b_hi))` converges to $\operatorname{AGM}(a_{\mathrm{lo}}, b_{\mathrm{hi}})$ (or $\operatorname{AGM}(b_{\mathrm{lo}}, a_{\mathrm{hi}})$) with final width $t - s \le 1$, which is **not guaranteed to contain $\operatorname{AGM}(a, b)$** whenever $a$ and $b$ have asymmetric bracket widths (typically $\Delta < 0$, where $b < a$ and `b_hi - b_lo > a_hi - a_lo`). Consequently, `[2*PI*S//t, 2*(PI+1)*S//s+1]` fails to enclose $\Omega^+ \cdot 2^{104}$, invalidating the certified rounding proof `2*residual < low` in `fricke.py:97-98`.

**Reproduced containment failures against 120-digit PARI `E.omega[1]`:**
- **3/21 shipped Fricke certificates** embed an `omega_interval` that does **not** contain $\Omega^+ \cdot 2^{104}$:
  - `22_N1141_p5_mod3.json` (`1141a1`, $\Delta < 0$): `width = 3`, `margin = (-1, +3)` (`lo` overshoots $\lfloor\Omega^+ 2^{104}\rfloor$ by `1`).
  - `28_N11_p7_mod2.json` (`11a3`, $\Delta < 0$): `width = 10`, `margin = (-11, +20)` (`lo` overshoots by `11`).
  - `30_N14_p13_mod2.json` (`14a2`, $\Delta < 0$): `width = 8`, `margin = (-15, +22)` (`lo` overshoots by `15`).
- Shipped `SAMPLES` / benchmark curves:
  - `8699a1` ($\Delta < 0$): `width = 5`, `margin = (-235, +239)` (`lo` overshoots by **235 units**, $47\times$ its claimed interval width).
  - `18745a1` ($\Delta < 0$): `width = 3`, `margin = (-40, +42)` (`lo` overshoots by **40 units**).

*(Note: All modular symbols in the 34 shipped certificates remain numerically exact because $235/2^{104} \approx 1.2\times 10^{-29} \ll 1/(2\cdot\text{grid})$ and are independently corroborated by Hecke traces, `--direct`, and PARI `mspadicseries`.)*

**Verified 4-line fix (`fricke.py:51-56`):** Run two monotone AGM loops — lower bound from `(a_lo, b_lo)` and upper bound from `(a_hi, b_hi)`:
```python
al, ah = isqrt(l*S), isqrt(h*S)+1
bl, bh = isqrt((3*lo+A*S+2*l)*S)//2, isqrt((3*hi+A*S+2*h)*S)//2+1
s, t = (al, bl) if al <= bl else (bl, al)
u, v = (ah, bh) if ah <= bh else (bh, ah)
for _ in range(32):
    s, t = isqrt(s*t), (s+t+1)//2
    u, v = isqrt(u*v), (u+v+1)//2
require(0 < s <= t and 0 < u <= v and s <= v, "AGM bracket")
return 2*PI*S//v, 2*(PI+1)*S//s+1
```
Tested on all 20 distinct Fricke curves (all 17 distinct curves across the 21 Fricke certificates + `8699a1`, `18745a1`, `2834d1`): **20/20 enclosed** (`8699a1`: `margin = (+234, +239)`, width `474`; `18745a1`: `(+41, +42)`, width `84`; `11a3`: `(+21, +20)`, width `42`). Regenerating the certificates via `suite.py --write` will update only `omega_interval` (and `max_grid_error_billionths` where affected) without changing any coefficient or Sha conclusion.

---

## 4. Benchmark Spot-Check (`5077a1` & `8699a1`, $p = 7 \bmod 49$)

Re-ran `benchmark.py`'s exact protocol (3 alternating fresh launches per arm, `--stack-mb 1536`, single-process peak RSS):

| Curve | Rank | $c_r \bmod 49$ | Audit CLI ms (MiB) | Audit Direct ms (MiB) | Audit Speedup / Mem | Shipped (`BENCHMARK.md`) |
|---|---:|---:|---:|---:|---:|---:|
| `5077a1` | 3 | 30 | `264.14` (`24.1`) | `457.65` (`251.5`) | **1.73× / 10.4×** | `1.65×` (`24.2` vs `252.4 MiB`) |
| `8699a1` | 2 | 18 | `291.07` (`23.6`) | `1142.01` (`735.4`) | **3.92× / 31.1×** | `3.81×` (`25.2` vs `736.3 MiB`) |

Both speedup and peak-memory advantage reproduce cleanly on this machine.

---

## 5. Non-Blocking UX & Documentation Suggestions

1. **Composite odd `-p` CLI error (`hecke_row.py:75`):** `-p 15` passes Python's `p > 2 and p % 2` check and emits a multi-line PARI stacktrace instead of a single-line CLI error; adding a tiny trial-division / Miller–Rabin primality check in Python would keep error output uniform.
2. **Enclosure regression test (`suite.py`):** Adding an assertion in `suite.py` checking `omega_interval` against 100-digit PARI `E.omega[1]` on every Fricke case would prevent future period-enclosure regressions.
3. **Positivity guard (`fricke.py:51`):** Explicitly guarding `require(3*lo + A*S + 2*l > 0, "period AGM bracket")` before `isqrt` yields a descriptive message if ever invoked on an extreme near-singular $\Delta < 0$ curve.

---

## 6. Follow-Up Sign-Off (`codex-track` `fe60dc7`) — PASS

Re-audited `codex-track` commit `fe60dc7` (`Enclose Fricke periods with directed AGM rounding and guard CLI prime inputs`) in an isolated temp extraction (`git archive fe60dc7 tools/hecke_row`, zero edits to `codex-track`):

- **Directed AGM rounding (`fricke.py:51-62`, `METHOD.md:65`):** Sound. Codex went beyond mixed two-sided rounding by directing *both* means on each side (`s, t = isqrt(s*t), (s+t)//2` rounded down on the lower pair; `u, v = isqrt(u*v-1)+1, (u+v+1)//2` rounded up on the upper pair, where $\lceil\sqrt{uv}\rceil = \operatorname{isqrt}(uv-1)+1$ for all $uv \ge 1$) and added `require(3*lo + A*S + 2*l > 0, "period AGM bracket")`. Since AM-GM preserves $s \le \lfloor\sqrt{st}\rfloor \le \lfloor(s+t)/2\rfloor \le \operatorname{AGM}(a_{\mathrm{lo}}, b_{\mathrm{lo}})$ and $\operatorname{AGM}(a_{\mathrm{hi}}, b_{\mathrm{hi}}) \le \lceil\sqrt{uv}\rceil \le \lceil(u+v)/2\rceil \le v$ inductively at every iteration, `[2*PI*S//v, 2*(PI+1)*S//s+1]` rigorously encloses $\Omega^+ \cdot 2^{104}$.
- **4 mixed-rounding regression controls (`suite.py:135` vs. 120-digit PARI `E.omega[1]*2^104`):** Independently verified that mixed rounding (`isqrt(u*v)` in the upper loop) misses $\lfloor\Omega^+ 2^{104}\rfloor$ by `-1` unit on all four curves, whereas `fe60dc7`'s directed rounding encloses **4/4**:
  - `(0,0,1,2,0)`: directed PASS (margins `+3, +5`, width `9`) vs. mixed FAIL (`-1, +5`).
  - `(0,0,1,4,14)`: directed PASS (margins `+3, +4`, width `8`) vs. mixed FAIL (`-1, +3`).
  - `(0,0,1,7,-1)`: directed PASS (margins `+3, +4`, width `8`) vs. mixed FAIL (`-1, +3`).
  - `(0,0,1,8,17)`: directed PASS (margins `+1, +5`, width `7`) vs. mixed FAIL (`-1, +3`).
- **Zero drift across all 34 certificates (`787cae4` vs. `fe60dc7`):** Programmatic field-by-field JSON comparison confirms **only** `symbols.omega_interval` changed, on exactly **17** of the 21 Fricke certificates; **0** other fields changed across all **34/34** certificates (identical modular symbols, `max_grid_error_billionths`, `integral`, `bsd`, and `conclusion`).
- **Full replay, suite & CLI prime guard:** `python -B suite.py` exited `0` (`Fricke period enclosures: 20/20`, `4/4`, `PASS {'certified': 25, 'vanishing_modulus': 2, 'inconclusive': 4, 'unsupported': 3}`); explicit `hecke_row.py --replay` matched **34/34** certificates (31 supported exit `0`, 3 unsupported exit `2`); and `hecke_row.py:77-80` cleanly rejected `p = 2, 9, 15, 4294967297` with single-line stderr `hecke_row: expected an odd prime p` and exit code `2` (4/4 PASS).
- **Final Verdict:** **PASS** (ready to move to `VERIFIED`).
