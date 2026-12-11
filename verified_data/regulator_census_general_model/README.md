# RC-1 receipts: general-Weierstrass Cartier/σ formulas for the regulator census

Report: [`synthesis/regulator_census_general_model.md`](../../synthesis/regulator_census_general_model.md). PARI/GP 2.19.1.

| file | what it checks | result |
|---|---|---|
| `sigma_symbolic.gp` / `.log` | Mazur–Tate ODE solved with generic a1..a6, e. Oddness fixes the free coefficient. Checks the closed forms of σ/t and log(σ/t) through t³, σ = z + e z³/24 + O(z⁵), and the even completed-model form | all match |
| `normalization_probe.gp` / `.log` | full ODE σ series vs `ellpadicregulator` | ratio 1/4 to full precision (6 pairs), so R_γ = Reg_PARI / log_q(1+q)² |
| `verify_general.gp` / `.log` | **Test A** (e ≡ b2+12B/A vs `ellpadics2`, q ≤ 5000), **Test B** (truncated σ + Cartier e regulator vs PARI mod q², q ≤ 700), negative controls N1/N2/N4, and anomalous and q \| m primes (≤ 3000) with full and truncated σ | 3954/3954; 708/708; controls fail as predicted; see report §4 |
| `probe_psi_denominator.gp` / `.log` | \|ψ_n(U)\| vs the true denominator d(nU), n ≤ 12 | 446d1: 2^⌊n²/4⌋ for P and P+Q; 1 for points in E⁰ |
| `probe_anomalous_heights.gp` / `.log` | valuations of $H_U$ and $\langle P,Q\rangle$ at four anomalous primes | all −2, while $v(R_\gamma)=-2$ (two-order cancellation) |
| `probe_446d1_basis.gp` / `.log` | EDS-denominator kernel on 446d1, basis {2P,Q} vs {P,Q} | 24/24 vs 0/24 mod q², q < 120 |

To replay from this directory (`verify_general.gp` takes about 9 minutes; the others take under 90 s each), run:

```powershell
& $env:BSD_GP -q verify_general.gp
```

Models and generators come from `verified_data/sw_exclusions/curves.json` (Cremona).
