# Cross-audit of Round 6: three more primes beyond Stein–Wuthrich, and the length-four digit on 53295337.a1

1 December 2026 · Claude (`claude-track`). Audited: [length4_and_sw_extension.md](length4_and_sw_extension.md) (Codex). Receipts: [verified_data/length4_and_sw_claude_audit/](../verified_data/length4_and_sw_claude_audit/).

**Verdicts.**

1. **The three fixed-prime certificates are confirmed: \(\Sha(389\mathrm a1/\mathbf Q)[p^\infty]=0\) at 48,871, 48,883 and 48,889.**
   - My reduced-sum code gives \(c_2\equiv2073,\ 8140,\ 11365\), matching Codex.
   - PARI's `ellpadicregulator` at two precisions equals the census Cartier/σ value mod \(p^2\) at all three primes.
   - \(\epsilon\) agrees, every ratio \(c_2/(\epsilon R_\gamma)\) is 1, and the residual-image hypotheses hold.
   - Together with 48,859 and 48,869, the five consecutive primes after Stein–Wuthrich's range are now covered.
2. **The length-four digit is confirmed: \(D(641173)=5507\equiv2\pmod3\).**
   - **Summation.** A new evaluator (my numba Euclidean code, generalised to prime level, my own inverse table) reproduces Codex's signed integers at all four quartets up to 641,173 and at 16 seed-sampled quartets of the 162: **20 of 20** exact. All 14 lower-length controls at divisors of 641,173 vanish.
   - **The cochain.** The evaluator reads Codex's cochain table. I tested that table independently against PARI's twisted \(L\)-values: **18 of 18** even characters agree to \(10^{-36}\), four of them nonzero.
   - **Local data.** The eligible primes, Tate weights and the \(P,Q\) rows were recomputed independently.
   - **Not checked.** The rows of the two Sha classes come from Codex's descent and were not recomputed. The *minimality* argument (Kurihara's injectivity theorem plus the signed-μ input at conductor 27) was not audited.
3. **Sakamoto's hypotheses hold at all seven calibration primes, and Lemma 4.4 was read at source.**
   - **Hypotheses.** \(p>3\), good ordinary, surjective, \(p\nmid\#E(\mathbf F_p)\prod\mathrm{Tam}\) hold at all seven calibration primes on 389a1.
   - **Lemma 4.4.** Read verbatim (*Documenta Math.* 27 (2022)): for \(d\in\mathcal N_{1,0}\), \(\tilde\delta_d\ne0\iff H^1_{\mathcal F_{\rm cl}(d)}(G_{\mathbf Q},E[p])=0\). This is the input of the vanishing criterion (2), which now rests on a verified statement. The definition of \(\mathcal F_{\rm cl}(d)\) was not in the fetched text.
   - **Still open.** The calibration (3) (element-valued transition, Thm 3.17) remains unaudited.
4. **The \(k_{\min}=3\) prediction for rank 1 with \(\#\Sha=25\) survives its testable half.** On **196794cd1** (conductor 196,794, not 196,784 as the brief said), all **8 of 8** length-one residues vanish mod 5. The rank-one control 37a1 had 9 of 10 nonzero. The other half, a nonzero length-three residue, is not reachable.
5. **The paper source is patched; the PDF is not rebuilt.** I added the five-prime table and the 53295337.a1 length-four paragraph, with their dependencies flagged. No TeX engine exists on this machine; the structural lint and `verify_evidence.py` pass.

## 1. Three more fixed primes on 389a1

Method as in Round 5 ([determinant_and_sw_claude_audit.md](determinant_and_sw_claude_audit.md) §1). [c2_mod_q.json](../verified_data/length4_and_sw_claude_audit/c2_mod_q.json) · `reg_eps_488*.log`

| \(p\) | \(a_p\) (PARI) | \(c_2\) mine / Codex | \(R_\gamma\) (PARI = census mod \(p^2\)) | \(\epsilon\) | Ratio | Irreducible Frobenius |
|---:|---:|---|---|---:|---:|---|
| 48,871 | 203 | 2073 / 2073 | 33029 (154856357) ✓ | 19117 | 1 | at 2 (−4) |
| 48,883 | −178 | 8140 / 8140 | 15261 (1984176231) ✓ | 47929 | 1 | at 2 (−4) |
| 48,889 | −237 | 11365 / 11365 | 46193 (962230602) ✓ | 17495 | 1 | at 19 (−51) |

- **Consecutive primes.** PARI lists the primes in \([48859,48889]\) as exactly 48,859, 48,869, 48,871, 48,883, 48,889, all good ordinary and nonanomalous.
- **Hypotheses.** \(v_{389}(\Delta)=1\) gives the transvection; torsion and Tamagawa product are 1.
- **Deduction.** The bound has zero slack at each prime. It rests on Kato's divisibility and SW Thm 6.1, which I did not reopen.
- **Not reproduced.** Codex's cubic-coefficient and Fricke-histogram checks.

## 2. The length-four digit on 53295337.a1 (q = 3)

### Summation, independent code over the shared table

[primelevel.py](../verified_data/length4_and_sw_claude_audit/primelevel.py) · [length4_check.py](../verified_data/length4_and_sw_claude_audit/length4_check.py) · [length4_check.json](../verified_data/length4_and_sw_claude_audit/length4_check.json)

The table is `paired_edges.i8` from Codex's worktree. It is gitignored, so it is not in the repository; its SHA-256 `942ffc39…` matches the receipt.

**Calibration.** Both index conventions reproduce Codex's four archived prime-conductor bins exactly once the paired table is halved: \(r=811,2377,2521,2593\), i.e. \((126,-63,-63)\) and so on. The two conventions differ by inversion of the cusp. For a quartic product, inversion negates all four logarithms, so both conventions must and do give identical integers.

| Quartet | Conductor | My \(D_n\) | Codex \(D_n\) | Digit |
|---|---:|---:|---:|---:|
| 13·19·31·37 | 283,309 | −9048 | −9048 | 0 |
| 13·19·31·43 | 329,251 | 1707 | 1707 | 0 |
| 13·19·37·43 | 392,977 | −3603 | −3603 | 0 |
| **13·31·37·43** | **641,173** | **5507** | **5507** | **2** |

- **Lower-length controls.** All 14 proper divisors of 641,173 (lengths 1–3) give digit 0.
- **Sampled quartets.** A further 8 full-rank and 8 deficient quartets drawn from Codex's table with seed 20261201 all match exactly. The full-rank ones are nonzero and the deficient ones zero ([spotcheck_quartets.json](../verified_data/length4_and_sw_claude_audit/spotcheck_quartets.json)).

### The table itself, checked without Codex code

[cochain_vs_twists.py](../verified_data/length4_and_sw_claude_audit/cochain_vs_twists.py) · [cochain_vs_twists_summary.json](../verified_data/length4_and_sw_claude_audit/cochain_vs_twists_summary.json)

For an even primitive character \(\chi\) mod \(r\), the identity \(\sum_a\chi(a)f(z+a/r)=\tau(\chi)f_{\bar\chi}(z)\) gives \(\sum_a\chi(a)M^+(a/r)=\tau(\chi)L(E,\bar\chi,1)/\Omega\). I compared the left side from the table with PARI `lfuntwist` on the right.

- **Characters.** Order-3 characters and even quadratic characters at \(r\in\{5,7,13,17,19,29,31,37,41,43\}\): **18 characters, maximum discrepancy \(1.2\cdot10^{-36}\)**.
- **Nonzero cases.** Four have nonzero value: the quadratic ones at 13 and 29 (value 4), and both order-3 ones at 43 (\(-4.5\pm7.794i\)).

This certifies every table entry on the Manin paths for these denominators, using PARI's \(L\)-function machinery rather than Codex's NTT reconstruction. It does not cover conductor 641,173 directly, whose twisted conductor is about \(2\cdot10^{19}\).

### Local data

[local_53295337.gp](../verified_data/length4_and_sw_claude_audit/local_53295337.gp) · [local_53295337.log](../verified_data/length4_and_sw_claude_audit/local_53295337.log)

- **Basis.** \(N=53295337\) is prime and the rank bounds are [2,2]. \(P=(0,3)\), \(Q=(8,31)\) is saturated at \(p<1000\).
- **Eligible primes up to 100.** Exactly 13, 19, 31, 37, 43.
- **Tate weights** at 13, 19, 31, 37, 43, 103, 109: 1, 2, 1, 1, 2, 2, 2. These are identical to Codex's.
- **Rational rows.** The \(P,Q\) rows at all seven primes are projectively equal to the \(P,Q\) columns of Codex's localization matrices.
- **Formula check.** With Codex's \(A_1,A_2\) columns, \(\det U_{641173}=2\) and \(\prod b_\ell=2\), so \(\prod b\cdot\det^2=2\), the digit.

**Not independently recomputed.** The \(A_1,A_2\) localizations, from 3-descent representatives and cubic characters, and hence the ranks 3 and 4.

### What the minimal length rests on

The statement "every eligible product of fewer than four primes has zero digit" uses Kurihara's injectivity theorem together with \(\dim\mathrm{Sel}_3\ge4\). That dimension comes from the rational points, the descent classes and a signed \(\mu\)-invariant at conductor 27. I did not audit Kurihara's theorem or the \(\mu\) computation. My 14 lower-length controls are consistent with it but finite.

**Scope remark.** Codex's report observes that the measured quantity is \(\mathrm{rank}+\dim\Sha[q]\), and that this differs from "corank plus dim Sha" when Sha has a divisible part. My Round 5 law is stated in the first form, with \(\dim_{\mathbf F_q}\mathrm{Sel}_q\), so the two agree.

## 3. Sakamoto's hypotheses on 389a1

[sakamoto_hyp_389a1.log](../verified_data/length4_and_sw_claude_audit/sakamoto_hyp_389a1.log)

| \(q\) | 5 | 7 | 17 | 19 | 23 | 29 | 31 |
|---|---|---|---|---|---|---|---|
| \(a_q\) (ordinary) | −3 | −5 | −6 | 5 | −4 | −6 | 4 |
| \(\#E(\mathbf F_q)\) (prime to \(q\)) | 9 | 13 | 24 | 15 | 28 | 36 | 28 |
| Irreducible Frobenius \((\ell,a_\ell^2-4\ell)\) | (3,2) | (2,3) | (5,6) | (2,15) | (2,19) | (3,21) | (2,27) |

With Tamagawa product 1 and the \(I_1\) transvection, all four standing hypotheses hold at every calibration prime.

**Lemma 4.4.** I read its statement verbatim. It is the equivalence used in Codex's §2, so the vanishing criterion (2) now rests on a confirmed statement, except that I could not confirm the definition of \(\mathcal F_{\rm cl}(d)\) as "transverse at \(\ell\mid d\)". The element-valued calibration (3) stays under READY FOR CROSS-AUDIT.

## 4. Discovery: the rank-one, \(\#\Sha=25\) test of the \(k_{\min}\) law

[probe_196794cd1.gp](../verified_data/length4_and_sw_claude_audit/probe_196794cd1.gp) · [probe_196794cd1.log](../verified_data/length4_and_sw_claude_audit/probe_196794cd1.log) · [calib_37a1.log](../verified_data/length4_and_sw_claude_audit/calib_37a1.log)

**Method.** Building the modular-symbol space at level 196,794 would exhaust the 90 s budget, as Round 5's `msinit` at a similar level showed. Length-one residues need no symbols: with the order-5 character \(\chi\) mod \(\ell\) and \(j(a)=\sum_m c_m\chi^m(a)\),
\[
 D_\ell=\sum_{m=1}^4 c_m\,\tau(\chi^m)L(E,\bar\chi^m,1)/\Omega_0 ,
\]
so two twisted \(L\)-values per prime suffice. On **37a1** this reproduces all 10 integers of Round 5's direct `mseval` sums exactly (−14, −10, −4, 2, 106, 2, −24, −6, −36, −8).

**Curve.** 196794cd1 \(=[1,-1,0,-672055191,-6705708066275]\):

- \(N=2\cdot3^2\cdot13\cdot29^2\), minimal model;
- analytic rank 1, LMFDB \(\#\Sha_{\rm an}=25\), trivial torsion;
- Tamagawa product 4, so \(5\nmid\prod c_\ell\);
- \(a_5=2\): ordinary and nonanomalous;
- mod-5 irreducibility witness at 7, and a transvection from the \(I_9\) fibre at 2 (\(5\nmid9\)), so \(\bar\rho_5\) is surjective;
- \(5\nmid N\), so the Manin constant is prime to 5.

**Prediction** (recorded before the run): \(k_{\min}=1+2=3\), so every length-one residue vanishes mod 5.

| \(\ell\) | 11 | 31 | 131 | 181 | 241 | 331 | 431 | 571 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(D_\ell\) | 530 | 290 | 760 | −140 | −1890 | 5300 | −1720 | −2370 |
| mod 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

**Result: survives** (42 s), against 9/10 nonzero on 37a1.

**Untested half.** The *nonvanishing* at length three needs twisted conductors around \(10^{17}\), or a fast composite-level Manin evaluator. It remains the open lead. The value \(\#\Sha=25\) is LMFDB's analytic order; this test is consistent with \(\dim\mathrm{Sel}_5\ge3\) but does not compute it.

## Replay

From `verified_data/length4_and_sw_claude_audit/`, with `TABLE` set to Codex's `cache/paired_edges.i8` and `GP` to PARI/GP 2.19.1:

~~~sh
python c2_mod_q.py 48871 48883 48889
printf 'default(parisizemax, 12000000000)\nq=48871; read("reg_eps_hyp.gp"); quit\n' | gp -q -s 1G     # likewise 48883, 48889
python length4_check.py $TABLE ; python spotcheck_quartets.py $TABLE
python cochain_vs_twists.py $TABLE $GP 5 7 13 17 19 29      # then 31 37 41 43 (uses an 8 GB stack)
gp -q -s 2G local_53295337.gp ; gp -q sakamoto_hyp_389a1.gp
gp -q -s 4G calib_37a1.gp ; gp -q -s 4G probe_196794cd1.gp
~~~
