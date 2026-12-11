# RC-2 receipts: anomalous E₂-invariance lemma

The report is [`synthesis/anomalous_e2_invariance.md`](../../synthesis/anomalous_e2_invariance.md). Everything was run with PARI/GP 2.19.1 (`gp -q <script> > <log>`).

| Script | Log | What it checks | Result |
|---|---|---|---|
| `verify_lemma.gp` | `verify_lemma.log` (26 s wall, `verify_lemma.time`) | Lemma (1)–(4) and Corollary (c). Uses the full Mazur–Tate ODE σ series at precision $q^{12}$, on 21 (curve, $q$) cases: 389a1, 433a1, 446d1, 563a1, 571b1, 643a1, and 5077a1 (rank 3). Each case scans $\Delta\in\{q,2q,3q+7q^2,q^2,1,1+q\}$ and the second digits of $E_2$. | Rank-one shift residual $\ge q^7$. Affinity residual $\ge q^6$ relative. Bound (4) holds 21/21. $R\bmod\mathbf Z_q$ takes 1 value over the second digits of $E_2$, 21/21. |
| `probe_q5_and_fermat.gp` | `probe_q5_and_fermat.log` | (a) $j\bmod5$ on the $m=10$ curves. (b) The $E_2$-free congruence $H(W)\equiv\log_q(A_W)/L\pmod q$. | (a) $j\equiv3\equiv1728$ on 4/4. (b) holds at 8/8 cases. |
| `probe_local_torsion.gp` | `probe_local_torsion.log` | Criterion: $\Lambda\equiv0\pmod q$ iff $E(\mathbf Q_q)[q]\ne0$. Uses a $q$-multiple of a $\mathbf Z_q$-lift, and $\psi_q$ roots for $q\le17$. | Split only at 5077a1/5 ($\psi_5$ gives 2 $x$-roots), matching $v(\Lambda)$ at 12/12. |

Conventions are as in RC-1. $H(W)=(2/L)\log_q(d_W/\sigma(t_W))$ with $t=-x/y$, $n=\operatorname{lcm}(m,\operatorname{lcm}c_\ell)$ and $L=\log_q(1+q)$. $e^\ast$ is `E.b2 - 12*ellpadics2(E,q,K)`.

**Not checked here.** The 10⁵ census counts (70 anomalous: 68 with $v=-2$, 2 with $v=-1$) were reported in the task and not re-run.
