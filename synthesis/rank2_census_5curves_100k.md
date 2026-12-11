# Generalized Section 6 $p$-adic Regulator Census on Five Non-CM Rank-2 Curves ($5 \le q \le 10^5$)

Date: 2026-12-11 · Agent: Gemini · Working directory: [`experiments/rank2_census/`](../experiments/rank2_census/)

## 1. General Weierstrass Formulas

For an arbitrary integral minimal Weierstrass model $E: y^2 + a_1 xy + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6$ with standard invariants $b_2 = a_1^2 + 4a_2$, $b_4 = 2a_4 + a_1a_3$, $b_6 = a_3^2 + 4a_6$, $b_8 = a_1^2 a_6 + 4a_2 a_6 - a_1 a_3 a_4 + a_2 a_3^2 - a_4^2$, and good ordinary prime $q \ge 5$:

1. **Completed-square cubic & Cartier recurrence (`cartier_general.c`):** Setting $Y = y + (a_1 x + a_3)/2$ gives $Y^2 = g(x) = x^3 + \frac{b_2}{4}x^2 + \frac{b_4}{2}x + \frac{b_6}{4}$ with $\omega = dx/(2Y)$ and $\eta = x\omega$. Reversing to $h(X) = X^3 g(1/X) = 1 + \frac{b_2}{4}X + \frac{b_4}{2}X^2 + \frac{b_6}{4}X^3$ avoids any shift when $b_6 \equiv 0 \pmod q$ and computes
   $$A = [x^{q-1}]g(x)^{(q-1)/2} = [X^{(q-1)/2}]h(X)^{(q-1)/2} \equiv a_q \pmod q, \qquad B = [x^{q-2}]g(x)^{(q-1)/2} = [X^{(q+1)/2}]h(X)^{(q-1)/2} \pmod q$$
   in $(q+1)/2$ steps with a single modular inversion. The unit-root splitting and Katz's $E_2(E, \omega)$ satisfy
   $$s_2 = \texttt{ellpadics2}(E, q) \equiv -\frac{B}{A} \pmod q, \qquad E_2(E, \omega) = b_2 - 12 s_2 \equiv b_2 + 12\frac{B}{A} \pmod q.$$
2. **Completed-square Mazur–Tate $\sigma_q$ expansion (`census.py`):** Using the odd completed-square formal parameter $t_Y = -x/Y = -2x/(2y + a_1 x + a_3)$ gives $\omega = (1 + \frac{b_2}{4}t_Y^2 + O(t_Y^4))\,dt_Y$ and $z = t_Y + \frac{b_2}{12}t_Y^3 + O(t_Y^5)$, eliminating both linear and cubic terms in $\sigma_q(t_Y)/t_Y$:
   $$\frac{\sigma_q(t_Y)}{t_Y} = 1 + \frac{2 b_2 + E_2}{24}\,t_Y^2 + O(t_Y^4) \in \mathbb{Z}_q[[t_Y^2]], \qquad \log_q\!\left(\frac{\sigma_q(t_Y)}{t_Y}\right) \equiv \beta\,t_Y^2 \pmod{q^4}, \quad \beta = \frac{2 b_2 + E_2}{24}.$$
   This holds uniformly across both nonanomalous (mod $q^3$) and anomalous (mod $q^4$) evaluations, including $q = 5$.
3. **Bad-prime component scaling & edge handlers:** Scaling generators by $k = \mathrm{lcm}_\ell(c_\ell)$ ($k = 2$ on `446d1` since $c_2 = 2$ and $P, P+Q \notin E^0(\mathbb{Q}_2)$; $k = 1$ on the other four curves) places $U \in \{kP, kQ, k(P+Q)\}$ inside $E^0(\mathbb{Q})$ with integral coordinates ($d_0 = 1$). Primes dividing $\psi_2(U) = 2y_0 + a_1 x_0 + a_3$ (such as $q = 7, 19, 409$ on `446d1`, $5, 13$ on `563a1`, and $5$ on `571b1`, `643a1`) are handled directly via $2U \in \widehat{E}(q\mathbb{Z}_q)$, and $n = 2q$ anomalous orders ($q = 5, a_5 = -4$) are handled via $n = c \cdot q$ scaling.

## 2. Target Curves Verified in PARI/GP

| Curve | Minimal Model $[a_1,a_2,a_3,a_4,a_6]$ | Saturated Generators $[P, Q]$ | $N$ | $\Delta$ | $j$ | Tors | Rank (`ellrank`) | $\mathrm{Tam}$ | $c_\infty$ | $\Sha_{\mathrm{an}}$ |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| `389a1` (ctrl) | `[0, 1, 1, -2, 0]` | `[[0, 0], [1, 0]]` | 389 | 389 | `1404928/389` | 1 | 2 | 1 | 2 | 1.000000 |
| `433a1` | `[1, 0, 0, 0, 1]` | `[[0, 1], [-1, 1]]` | 433 | $-433$ | `-1/433` | 1 | 2 | 1 | 1 | 1.000000 |
| `446d1` | `[1, -1, 0, -4, 4]` | `[[2, 0], [1, 0]]` | 446 | 892 | `8120601/892` | 1 | 2 | 2 ($c_2=2$) | 2 | 1.000000 |
| `563a1` | `[1, 1, 1, -15, 16]` | `[[2, -2], [4, 4]]` | 563 | $-563$ | `-374805361/563` | 1 | 2 | 1 | 1 | 1.000000 |
| `571b1` | `[0, 1, 1, -4, 2]` | `[[1, 0], [0, 1]]` | 571 | $-571$ | `-8998912/571` | 1 | 2 | 1 | 1 | 1.000000 |
| `643a1` | `[1, 0, 0, -4, 3]` | `[[1, 0], [2, 1]]` | 643 | $-643$ | `-7189057/643` | 1 | 2 | 1 | 1 | 1.000000 |

## 3. Audit & Cross-Verification

- **Step 3 PARI audit (`5 <= q <= 200`, [`audit_5_200.json`](../experiments/rank2_census/results/audit_5_200.json)):** **255/255** good ordinary pairs across `389a1` (43) + the 5 target curves (42, 42, 44, 43, 41) matched PARI `ellap`, `ellpadics2`, and `ellpadicregulator` (valuation, mod-$q$ and mod-$q^2$ nonanomalous residues, mod-$q^3$ scaled anomalous residues, and weighted Weierstrass checks) with **0 mismatches** (`2.185 s`).
- **Full-range cross-verification ([`cross_verification.json`](../experiments/rank2_census/results/cross_verification.json)):**
  - **47,950/47,950** traces $a_q$ ($5 \le q \le 10^5$) verified against PARI `ellan`.
  - **25,655/25,655** rows ($5 \le q < 50{,}000$) reconciled identically against `verified_data/sw_exclusions/scan/regulators.csv` (reduction, $a_q$, valuation, leading digit).
  - **8/8** exceptional primes ($v_q(R_\gamma) \ge 1$) independently certified via PARI `ellpadicregulator` + `ellpadics2` (exact valuation, two digits, and $E_2 \bmod q$).
  - **24/24** PARI spot-checks passed (`(446d1, 409)` edge case, both $v_5=-1$ anomalous primes, and all 21 anomalous primes above $50{,}000$).

## 4. $5 \le q \le 10^5$ Census Summary

| Curve | Good Ordinary | Supersingular | Bad | Anomalous ($v_q(R_\gamma)$) | Exceptional Primes ($v_q(R_\gamma) \ge 1$) | $\sum_{\text{good ord}} 1/q$ |
|---|---:|---:|---:|---|---|---:|
| `433a1` | 9,553 | 36 | 1 | 14 (all $v=-2$: `5, 541, 2029, 4993, 5101, 14923, 16763, 18133, 18679, 25189, 30133, 53479, 58189, 76403`) | **`13`** ($v=1$), **`78467`** ($v=1$, **NEW**) | 1.8491 |
| `446d1` | 9,561 | 28 | 1 | 13 (`5`: **$v=-1$**; 12 with $v=-2$: `17, 1153, 3821, 6029, 7393, 13711, 19471, 87523, 90359, 91019, 95621, 97327`) | **`7`** ($v=1$), **`3001`** ($v=1$) | 1.7948 |
| `563a1` | 9,559 | 30 | 1 | 11 (`5`: **$v=-1$**; 10 with $v=-2$: `71, 223, 401, 4243, 26959, 34687, 49681, 59113, 70003, 74449`) | **`4723`** ($v=1$), **`15773`** ($v=1$) | 1.8667 |
| `571b1` | 9,553 | 36 | 1 | 16 (all $v=-2$: `1993, 2593, 4139, 5419, 6763, 20749, 21481, 22003, 44683, 53017, 57853, 60103, 78803, 79829, 84589, 93763`) | **`4211`** ($v=1$) | 1.8454 |
| `643a1` | 9,554 | 35 | 1 | 16 (all $v=-2$: `971, 1409, 2851, 3109, 3511, 5101, 6709, 7681, 8779, 12251, 17137, 26501, 41263, 52579, 71389, 79657`) | **`91513`** ($v=1$, **NEW**) | 1.8139 |
| **Total** | **47,780** | **165** | **5** | **70** (68 with $v=-2$, 2 with $v=-1$) | **8 hits** (all $v=1$; 2 new above $50{,}000$) | **9.1700** |

### Exceptional Prime PARI Certificates ($v_q(R_\gamma) = 1$)
- `(433a1, 13)`: $a_{13} = -5$, $E_2 \equiv 9 \pmod{13}$, $R_\gamma \equiv 1 \cdot 13 \pmod{13^2}$ ($R_\gamma/13 \equiv 92 \pmod{13^2}$).
- **`(433a1, 78467)` (NEW)**: $a_{78467} = -424$, $E_2 \equiv 61669 \pmod{78467}$, $R_\gamma \equiv 42477 \cdot 78467 \pmod{78467^2}$ ($R_\gamma/78467 \equiv 219671610 \pmod{78467^2}$).
- `(446d1, 7)`: $a_7 = -4$, $E_2 \equiv 6 \pmod 7$, $R_\gamma \equiv 2 \cdot 7 \pmod{7^2}$.
- `(446d1, 3001)`: $a_{3001} = 38$, $E_2 \equiv 768 \pmod{3001}$, $R_\gamma \equiv 810 \cdot 3001 \pmod{3001^2}$.
- `(563a1, 4723)`: $a_{4723} = 70$, $E_2 \equiv 2984 \pmod{4723}$, $R_\gamma \equiv 808 \cdot 4723 \pmod{4723^2}$.
- `(563a1, 15773)`: $a_{15773} = -113$, $E_2 \equiv 2714 \pmod{15773}$, $R_\gamma \equiv 10760 \cdot 15773 \pmod{15773^2}$.
- `(571b1, 4211)`: $a_{4211} = -105$, $E_2 \equiv 1043 \pmod{4211}$, $R_\gamma \equiv 2708 \cdot 4211 \pmod{4211^2}$.
- **`(643a1, 91513)` (NEW)**: $a_{91513} = 226$, $E_2 \equiv 8827 \pmod{91513}$, $R_\gamma \equiv 42861 \cdot 91513 \pmod{91513^2}$ ($R_\gamma/91513 \equiv 7226915984 \pmod{91513^2}$).

## 5. Exploratory Probe: Anomalous $v_5(R_\gamma) = -1$ Induces $v_5(c_2) = 1$ and $\lambda = 6$

On `(446d1, 5)` and `(563a1, 5)` (both anomalous with $a_5 = -4$, $n = 2 \cdot 5 = 10$), we observed $v_5(R_\gamma) = -1$ rather than the generic $-2$. Since the ordinary Euler factor $(1 - \alpha^{-1})^2$ has valuation $+2$ at an anomalous prime, $v_5(\epsilon R_\gamma) = 2 + (-1) = +1$, predicting $v_5(c_2) = 1$ even at an anomalous prime. Testing `mspadicseries` in PARI/GP confirmed:
- **`(433a1, 5)` (control, $v_5(R_\gamma) = -2$):** $v_5(c_2) = 0$, $\mu = 0$, $\lambda = 2$, $c_2 / (\mathrm{Tam}\cdot \epsilon R_\gamma) \equiv 1 \pmod 5$.
- **`(446d1, 5)` ($v_5(R_\gamma) = -1$):** $v_5(c_2) = 1$, $\mu = 0$, **$\lambda = 6$** (`valuations[0..8] = [inf, inf, 1, 1, 2, 1, 0, 1, 0]`), $c_2 / (\mathrm{Tam}\cdot \epsilon R_\gamma) \equiv 2 = c_\infty \pmod 5$ (zero slack $\implies \Sha[5^\infty] = 0$).
- **`(563a1, 5)` ($v_5(R_\gamma) = -1$):** $v_5(c_2) = 1$, $\mu = 0$, **$\lambda = 6$** (`valuations[0..8] = [inf, inf, 1, 2, 1, 1, 0, 0, 0]`), $c_2 / (\mathrm{Tam}\cdot \epsilon R_\gamma) \equiv 1 = c_\infty \pmod 5$ (zero slack $\implies \Sha[5^\infty] = 0$).
