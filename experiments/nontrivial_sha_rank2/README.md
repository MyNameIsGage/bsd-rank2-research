# Season 2 Experiment 6: Non-Trivial $\Sha[p^\infty]$ Detection in Rank 2

This experiment tests the converse direction of our paired Hecke-row $p$-adic $L$-function engine: on rank-2 elliptic curves over $\mathbb{Q}$ with analytic $\#\Sha(E/\mathbb{Q}) = p^2$ (at good ordinary, nonanomalous primes $p$ with $p \nmid \mathrm{Tam}(E)$ and trivial rational torsion), we verify that the paired Hecke-row invariant cleanly detects the extra $p^2$ vanishing $v_p(c_2) \ge v_p(R_\gamma) + 2$, and we push one precision higher ($\bmod p^3$ and $\bmod p^4$) to verify exact leading-digit agreement with $p$-adic BSD:
$$c_{2,\mathrm{full}} \equiv \mathrm{Tam}(E) \cdot \varepsilon_p \cdot \#\Sha_{\mathrm{an}}(E/\mathbb{Q}) \cdot R_\gamma(E) \pmod{p^k}.$$

## 1. Candidate Discovery (Cremona Exhaustive Scan + Tamagawa-Drop Twists)

1. **Exhaustive Cremona scan (`find_candidates.py` -> `cremona_rank2_sha_gt1.json`):** Scanning all 50 `allbsd` files in `JohnCremona/ecdata` ($N < 500{,}000$) confirms **42** rank-2 curves with $\Sha_{\mathrm{an}} > 1$ (21 squarefree, starting at `194040co6` and `194766c4`), and **all 42 have $\Sha_{\mathrm{an}} = 4$**. No rank-2 elliptic curve of conductor $N < 500{,}000$ has $\Sha_{\mathrm{an}} \ge 9$.
2. **Engineered Tamagawa-drop twist construction (`extract_seeds_p5_p7.py`, `run_seeds_hunt.gp`):** By twisting small-conductor Cremona $p$-isogeny classes with large $p$-Tamagawa drops ($\ge p^3$) by fundamental discriminants $D$ satisfying $\left(\frac{D}{p}\right) a_p(E_0) \not\equiv 0, 1 \pmod p$ (forcing good ordinary, nonanomalous reduction at $p$ and eliminating $p$-torsion), we constructed three clean rank-2 targets with trivial torsion, $p \nmid \mathrm{Tam}(E)$, $v_p(R_\gamma) = 0$, and $\#\Sha_{\mathrm{an}} = p^2$:
   - **`10906l^(57)#2`** ($p = 5$, $\#\Sha_{\mathrm{an}} = 25$, $N = 1{,}864{,}926$, $a_5 = -1$, $\mathrm{Tam} = 4$, $c_\infty = 2$):
     `[1, -1, 1, -73207166603, -7623904850095795]`
   - **`8778x^(-143)#2`** ($p = 5$, $\#\Sha_{\mathrm{an}} = 25$, $N = 16{,}318{,}302$, $a_5 = -1$, $\mathrm{Tam} = 16$, $c_\infty = 1$):
     `[1, 0, 0, -3389277380486, 2401644557095018104]`
   - **`2590c^(44)#3`** ($p = 3$, $\#\Sha_{\mathrm{an}} = 9$, $N = 2{,}507{,}120$, $a_3 = 2$, $\mathrm{Tam} = 8$, $c_\infty = 1$):
     `[0, -1, 0, -147818480, -1115224720960]`
3. **Controls (`#\Sha = 1` at the same primes $p = 5, 3$):**
   - **`389a1`** ($p = 5$, $\#\Sha = 1$, $v_5(R_\gamma) = 0$, $\mathrm{Tam} = 1$, $c_\infty = 2$)
   - **`10906l^(77)#2`** ($p = 5$, same `10906l` twist family, $a_5 = -1$, $\mathrm{Tam} = 16$, $\#\Sha = 1$, **$v_5(R_\gamma) = 1$** — separates a regulator zero $v_5(c_2) = 1$ from a $\Sha$ zero $v_5(c_2) = 2$!)
   - **`563a1`** ($p = 3$, $\#\Sha = 1$, $v_3(R_\gamma) = 0$, $\mathrm{Tam} = 1$, $c_\infty = 1$)

## 2. Main Results (`hecke_sha_engine.py` -> `summary_nontrivial_sha.json`)

Modular symbols $2 s_{\mathrm{conn}}(a/m)$ are computed via the Atkin–Lehner $W_N$ Fourier evaluator (valid for arbitrary conductor $N$ with $\gcd(m, N) = 1$, max rounding residual $\le 4.11 \times 10^{-10}$ across all 6 curves and all depths $m \le 625$), verified by **100% exact integer evenness and Hecke $T_p$ identities** at every parent (`624` evenness + `124` Hecke $T_5$ checks per $p=5$ curve; `242` evenness + `80` Hecke $T_3$ checks per $p=3$ curve).

For every curve, `M_0 = M_1 = 0` holds modulo $p^2$, $p^3$ (and $p^4$ at $p=3$), and all three mod-$p^2$ integrators (paired depth-2 Hecke-row, raw-moment depth-2, and direct depth-3 Mazur–Tate) agree bit-for-bit:

| Curve | Role | $N$ | $p$ | $a_p$ | $\mathrm{Tam}$ | $c_\infty$ | $\#\Sha_{\mathrm{an}}$ | $v_p(R_\gamma)$ | $c_2 \bmod p^2$ (paired = raw = direct) | BSD $\bmod p^2$ | $c_2 \bmod p^3$ | BSD $\bmod p^3$ | $c_2 \bmod p^4$ | $(\mu, \lambda)$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `389a1` | Control ($\#\Sha=1$) | 389 | 5 | $-3$ | 1 | 2 | 1 | 0 | **24** | 24 | **49** | 49 | — | $(0, 2)$ |
| `10906l^(77)#2` | Same-family control ($v_5(R_\gamma)=1$) | 9,237,382 | 5 | $-1$ | 16 | 2 | 1 | 1 | **10** | 10 | **10** | 10 | — | $(1, 2)$ |
| `10906l^(57)#2` | **Target ($\#\Sha = 25$)** | 1,864,926 | 5 | $-1$ | 4 | 2 | **25** | 0 | **0** | 0 | **100** | 100 | — | $(2, 2)$ |
| `8778x^(-143)#2` | **Target ($\#\Sha = 25$)** | 16,318,302 | 5 | $-1$ | 16 | 1 | **25** | 0 | **0** | 0 | **100** | 100 | — | $(1, 4)$ |
| `563a1` | Control ($\#\Sha=1$) | 563 | 3 | $-1$ | 1 | 1 | 1 | 0 | **1** | 1 | **19** | 19 | **46** (= BSD) | $(0, 2)$ |
| `2590c^(44)#3` | **Target ($\#\Sha = 9$)** | 2,507,120 | 3 | $2$ | 8 | 1 | **9** | 0 | **0** | 0 | **9** | 9 | **63** (= BSD) | $(2, 2)$ |

### Key Structural Findings

1. **Clean $\Sha$-vs-Regulator Separation at $p = 5$:**
   - `389a1` ($\#\Sha=1, v_5(R_\gamma)=0$): $v_5(c_2) = 0$ ($c_2 \equiv 24 \pmod{25}$).
   - `10906l^(77)#2` ($\#\Sha=1, v_5(R_\gamma)=1$): $v_5(c_2) = 1$ ($c_2 \equiv 10 \not\equiv 0 \pmod{25}$).
   - `10906l^(57)#2` and `8778x^(-143)#2` ($\#\Sha=25, v_5(R_\gamma)=0$): **$v_5(c_2) = 2$** ($c_2 \equiv 0 \pmod{25}$, $c_2 \equiv 100 = 4 \cdot 5^2 \pmod{125}$ matching $\mathrm{Tam}\cdot\varepsilon_5\cdot 25\cdot R_\gamma$ exactly).
2. **Nontrivial Paired Hecke-Row Cancellation on `8778x^(-143)#2`:**
   - Unlike `10906l^(57)#2` (where $\Omega_1(\#1)/\Omega_1(\#2) = 5$ makes all symbols divisible by 5), `8778x^(-143)#2` has **equal real periods** (`iso_omega_ratios = [1, 1]`) and **primitive mod-5 modular symbols** (`symbol_p_div = 0` at depths 2, 3, 4).
   - Modulo 25, neither the depth-2 constant term (`10`) nor the depth-2 Hecke-row derivative correction (`15`) vanishes individually; they cancel nontrivially (`10 + 15 ≡ 0 mod 25`), and at `mod 125` we read $c_0 \dots c_6 \equiv [0, 0, 100, 50, 110, 20, 120]$, showing **$\mu = 1, \lambda = 4$** (a mixed Greenberg–Vatsal $\mu$-shift + $\lambda$-jump, in contrast to pure $\mu$-shift $(\mu, \lambda) = (2, 2)$ on `10906l^(57)#2` and `2590c^(44)#3`).
3. **Two Nonzero $3$-adic Digits Verified on `2590c^(44)#3`:**
   - Depth-5 ($m = 243$) integration gives $c_2 \equiv 63 = 7 \cdot 3^2 \pmod{81}$, matching $\mathrm{Tam}\cdot\varepsilon_3\cdot 9\cdot R_\gamma \equiv 63 \pmod{81}$ to two full nonzero $3$-adic digits.

## 3. Exploratory Probe: Optimal Prime-Conductor `#Sha = 9` at Supersingular $p = 3$ (`probe_53295337_ss3.py`)

To contrast isogeny-induced $\Sha$ against an **optimal, prime-conductor, trivial-isogeny-class** curve (`iso_size = 1`, zero period-ratio shift), we probed `53295337.a1` (`[1, -1, 0, 94, 9]`, $N = 53{,}295{,}337$, $\mathrm{Tam} = 1$, $\mathrm{tors} = 1$, $\#\Sha_{\mathrm{an}} = 9$, $a_3 = 0$ supersingular) alongside the optimal `#Sha = 1` supersingular-$p=3$ rank-2 control `N = 1531` (`[0, 0, 1, -14, 20]`, prime conductor $1531$, generators `(2, 0)` and `(9/4, -1/8)`) through layer $\theta_3$ ($m = 81$, max Fourier residual $2.10 \times 10^{-12}$, 80/80 evenness + 26/26 exact integer Hecke $T_3$ checks):

- **Control `N = 1531` ($\#\Sha = 1$, $v_3(R_{\gamma,\omega}) = v_3(R_{\gamma,\varphi(\omega)}) = 0$):** $\theta_1 = [0, -3, -1]$, $\theta_2 = [0, 0, -3, -15, -31, \dots]$, $\theta_3[2] = 363 = 121 \cdot 3$ ($\mu^\pm = 0, \lambda^\pm = 2$).
- **`53295337.a1` ($\#\Sha = 9$, $v_3(R_{\gamma,\omega}) = 2, v_3(R_{\gamma,\varphi(\omega)}) = 0$):**
  - $\theta_1 = [0, -9, -3]$ ($c_2^+ \equiv 0 \pmod 3$).
  - $\theta_2(T) = 9T^2 + 18T^3 + 15T^4 + 6T^5 + T^6 = T^2(T^2+3T+3)^2 = T^2 \Phi_1(1+T)^2$, so dividing by $\tilde\omega_2^-(T) = \Phi_1(1+T)$ gives **$L_3^-(T) \equiv T^4 \pmod 3$**, establishing a **pure $\lambda$-jump ($\mu^- = 0, \lambda^- = 4$)** with primitive mod-3 symbols (`symbol_v3 = 0` at depths 3 and 4).
  - $\theta_3[2] = -2835 = -35 \cdot 3^4$ (compared to $3^1$ on the control), giving $c_2^+ \equiv 0 \pmod{27}$, consistent with $v_3(\#\Sha \cdot R_{\gamma,\omega}) = 2 + 2 = 4$.

## 4. Reproducibility & Receipts

```bash
python -B hecke_sha_engine.py
python -B probe_53295337_ss3.py
```

| File | SHA-256 (prefix) | Purpose |
| :--- | :--- | :--- |
| `summary_nontrivial_sha.json` | `9b8b437cf9b6ec9c` | Consolidated 6-curve table and BSD verification flags |
| `receipt_10906l_D57_c2_p5.json` | `5720d3450246fe2f` | `10906l^(57)#2` ($p=5, \#\Sha=25$) full receipt |
| `receipt_8778x_Dm143_c2_p5.json` | `55bef8183ae57dea` | `8778x^(-143)#2` ($p=5, \#\Sha=25$) full receipt |
| `receipt_2590c_D44_c3_p3.json` | `a3ac93ae0bdc5928` | `2590c^(44)#3` ($p=3, \#\Sha=9$) full receipt |
| `receipt_10906l_D77_c2_p5.json` | `ca1ae6d2ef228a52` | `10906l^(77)#2` ($p=5, \#\Sha=1, v_5(R_\gamma)=1$) control |
| `receipt_389a1_p5.json` | `02ef546f6569c992` | `389a1` ($p=5, \#\Sha=1$) control |
| `receipt_563a1_p3.json` | `193261114db3a017` | `563a1` ($p=3, \#\Sha=1$) control |
| `probe_53295337_ss3.json` | `d5f1d48012d3743c` | Optimal prime-conductor `53295337.a1` ($p=3$ ss, $\#\Sha=9$) vs `N=1531` |
| `cremona_rank2_sha_gt1.json` | `dff52e91d301813d` | Exhaustive Cremona $N < 500{,}000$ scan (42 curves, all $\#\Sha=4$) |
