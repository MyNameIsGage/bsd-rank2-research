# RC-3 receipts: rank-3 p-adic regulator census for 5077a1

The report is [`synthesis/rank3_5077a1.md`](../../synthesis/rank3_5077a1.md). Everything was run with PARI/GP 2.19.1 (`gp -q <script> > <log>`) from this directory.

| Script | Output | What it does | Result |
|---|---|---|---|
| `curve_check.gp` | `curve_check.log` | Model, conductor, discriminant, torsion, Tamagawa number, analytic rank, saturation below 1000, polarization points, timing of PARI routines | 5077 prime, torsion 0, $c=1$, rank 3; PARI takes about 18 s per prime at $q\approx10^5$ |
| `sigma_tprime.gp` | `sigma_tprime.log` | Symbolic $\log(\sigma/t')$ in $u=t'^2$ from the Mazur–Tate ODE | $\tfrac{e}{24}u-\tfrac{35}{12}u^2+O(u^3)$; odd part 0 |
| `kernel.gp` | — | The kernel: Cartier $e$, EDS $d$ and $A$, even σ series, $3\times3$ Gram, $R_\gamma$ | — |
| `audit.gp` | `audit.log` (`audit_v1_no_u2_term.log` = first kernel without the $u^2$ term) | (a) EDS vs exact `ellmul`. (b) Every good $q\le300$ and 887 vs `ellpadicregulator` | 354/354; 54/54 mod $q^2$ plus 887 mod $\mathbf Z_q$ (v1: 887 FAIL) |
| `audit_large.gp` | `audit_large.log`, `.time` | 12 ordinary primes near $10^3$, $10^4$, $3\cdot10^4$, $10^5$ vs `ellpadicregulator` | 12/12 mod $q^2$ |
| `probe_pari_components.gp` | `probe_pari_components.log` | Meaning of PARI's height components $[M_1,M_2]$ | $M_1$: $E_2=b_2$; $M_2=-\Lambda\Lambda^{\mathsf T}$; reg $=\det(M_1-s_2M_2)$, 10/10 |
| `census.gp` | `census.csv`, `census.log`, `census.time` | All good $5\le q\le10^5$ (delete `census.csv` before rerunning: `write` appends) | 9,589 primes, 112 s; one exceptional prime ($q=661$, $v=1$) |
| `make_hits.py` | `hits_list.gp`, `census_summary.json` | Selects the hits and anomalous primes; writes the summary | — |
| `hits_verify.gp` | `hits_verify.log`, `.time` | PARI `ellpadicregulator` + `ellpadics2` at every hit and anomalous prime, plus the split flag | 11/11 confirmed; split only at $q=5$ |
| `probe_fermat_det.gp` | `probe_fermat_det.log` | Exploration: $E_2$-free Fermat-quotient determinant vs the census for $q\le5000$; rank at 661 | 651/651; only zero is 661; rank 2 |
| `probe_v1_digit.gp` | `probe_v1_digit.log` | Exploration: is the unit digit $-1$ at $v=1$ primes? | No: 1 (433a1/13), 2 (446d1/7), −1 (661) |
