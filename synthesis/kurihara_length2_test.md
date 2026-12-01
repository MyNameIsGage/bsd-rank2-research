# Length-two Kurihara derivatives on 389a1 at q = 17–31, and tame witnesses at q = 139, 149

1 December 2026 · Claude (`claude-track`). Receipts, scripts and logs: [verified_data/kurihara_length2/](../verified_data/kurihara_length2/).

**Result.** At each \(q\in\{17,19,23,29,31\}\), the first admissible pair in the pre-fixed scan order already gives a nonzero mod-\(q\) length-two Kurihara derivative \(\bar\delta_{\ell_1\ell_2}\) on \(E=389\mathrm a1\). All ten factors have one-dimensional \(E(\mathbf F_\ell)[q]\). Each nonvanishing was computed twice: by a fast Manin-symbol evaluator, and directly with PARI `mseval` over every unit \(a\bmod n\). The two \(q\times q\) integer bin matrices are identical. By Kim's Theorem 1.8, each certificate gives \(\Sha(E/\mathbf Q)[q^\infty]=0\) without assuming \(\Sha\) finite. The board already had this conclusion at these \(q\) from other certificates, so this is an independent consistency check.

**Beyond the certificates.** I computed 140 pairs, all 28 pairs among the first eight admissible primes at each \(q\). Ten vanish. In **all 140** the residue vanishes exactly when the \(2\times2\) matrix of images of \(P=(0,0)\), \(Q=(1,0)\) in \(E(\mathbf F_{\ell_1})/q\oplus E(\mathbf F_{\ell_2})/q\) is singular. This is the zero pattern Kolyvagin-system theory predicts when \(\mathrm{Sel}_q=\langle P,Q\rangle\). The rule is observed, not proved.

**Correction to the task premise.** 139 and 149 are **not** supersingular for 389a1. PARI gives \(a_{139}=16\), \(\#E(\mathbf F_{139})=124\), \(a_{149}=10\), \(\#E(\mathbf F_{149})=140\): both are good ordinary, nonanomalous primes. The supersingular primes below 3000 are 107, 599, 1049 and 2957. I ran the tame Mazur–Tate witness at 139 and 149 as asked, labelled as ordinary. The true next supersingular prime, 599, is out of reach of this method. The first eligible \(r\) would be near \(599^5\approx8\cdot10^{13}\) times a log factor, and the moment sum is linear in \(r\).

**Both witnesses are nonzero.** At \(q=139\) the smallest eligible prime \(r=611{,}181{,}424{,}853\) gives \(h_r=57\). At \(q=149\) the smallest eligible prime \(r=1{,}042{,}156{,}455{,}871\) gives \(h_r=126\). Each was found by a complete scan of the progression, and each \(h_r\) is an exact integer sum over the whole group, roughly \(r/4\) orbit representatives. With the board's audited Ota–Rubin and Bullach–Honnor implication, these give \(\Sha(E/\mathbf Q)[139^\infty]=\Sha(E/\mathbf Q)[149^\infty]=0\). They are fixed-prime certificates.

## 1. The length-two Kurihara derivative

### Definition and normalization

An auxiliary prime \(\ell\) is *admissible* for \(q\) when \(\ell\nmid389q\), \(\ell\equiv1\pmod q\) and \(a_\ell\equiv\ell+1\pmod q\). This is Kim's \(\mathcal N_1\). For admissible \(\ell_1\ne\ell_2\), \(n=\ell_1\ell_2\), and least primitive roots \(g_i\bmod\ell_i\), put
\[
 D_n=\sum_{a\in(\mathbf Z/n)^\times} j_1(a)\,j_2(a)\,M^+(a/n),\qquad j_i(a)=\log_{g_i}(a\bmod\ell_i)\ \text{reduced into }[0,q-1].
\]
Here \(M^+(a/n)\) is the PARI `msfromell(E,1)` plus symbol on \(\{\infty\to a/n\}\). It is integral, in units of the identity-component real period \(\Omega_0\). Kim's \(\tilde\delta_n\) uses the full real period \(\Omega^+=2\Omega_0\) (\(\Delta=389>0\)), so \(\bar\delta_n=D_n/2\bmod q\). A change of generator multiplies \(\bar\delta_n\) by a unit, so nonvanishing does not depend on these choices. This is the convention of the deep-dive's table.

**Calibration.** The code reproduces the deep-dive's five integers **exactly**: −6, −2730, 1668, 37852 and 3256 at \((5;41,61)\), \((7;113,281)\), \((7;113,673)\), \((11;397,991)\) and \((13;131,911)\). It also agrees with PARI `mseval` on 2,447 of 2,447 random coprime fractions \(a/n\) with \(n\le10^{12}\). [kurihara_pairs.json](../verified_data/kurihara_length2/kurihara_pairs.json) (`anchors`) · [manin_table.txt](../verified_data/kurihara_length2/manin_table.txt)

### What a nonzero length-two residue proves

I re-read Kim's Theorem 1.8 in arXiv:2203.12159v6. Its hypotheses are \(p\ge5\), \(\bar\rho\) surjective, the Manin constant prime to \(p\), and \(\operatorname{ord}(\tilde\delta)<\infty\). Its conclusions (1) and (3) do **not** assume \(\Sha\) finite:
\[
 \operatorname{cork}\mathrm{Sel}(\mathbf Q,E[p^\infty])=\operatorname{ord}(\tilde\delta),\qquad
 \operatorname{length}\big(\mathrm{Sel}/\mathrm{div}\big)=\partial^{(\operatorname{ord})}(\tilde\delta)-\partial^{(\infty)}(\tilde\delta).
\]
Suppose \(\bar\delta_{\ell_1\ell_2}\ne0\) for some \(\ell_1,\ell_2\in\mathcal N_1\). The argument has four steps.

1. **Finite order.** \(\operatorname{ord}(\tilde\delta)\le2<\infty\). The finiteness hypothesis is thus established by the computation itself, not assumed.
2. **Corank.** The corank is at least \(\operatorname{rk}E(\mathbf Q)=2\). So \(\operatorname{ord}=2\) and \(\partial^{(2)}=0\).
3. **Length.** Both \(\partial^{(\infty)}\ge0\) and the length \(\ge0\). So the length is \(0\), and \(\partial^{(\infty)}=0\) as well.
4. **Conclusion.** \(\mathrm{Sel}_{q^\infty}\cong(\mathbf Q_q/\mathbf Z_q)^2\). It contains \(E(\mathbf Q)\otimes\mathbf Q_q/\mathbf Z_q\), which has corank 2, so the two are equal and \(\Sha(E/\mathbf Q)[q^\infty]=0\).

**Castella–Sano's Theorem B is not needed for this direction.** It predicts \(\partial^{(\infty)}=\mathscr M_\infty=\operatorname{ord}_q(\mathrm{Tam})=0\), which is consistent with step 3 but is not an input. Castella–Sano is needed for the converse direction: if \(\Sha[q]=0\), some length-two derivative is nonzero. The deep-dive's equivalence uses both. The deduction here rests on one result, Kim's Thm 1.8, a preprint to appear in *Amer. J. Math.*. I checked the statement of that theorem; I did not audit its proof. The IMC enters Kim's paper only through the separate nonvanishing results, which a computed nonzero derivative replaces.

**Hypotheses at these \(q\)** ([hypotheses.log](../verified_data/kurihara_length2/hypotheses.log)):

- **Reduction and Tamagawa number.** \(N=389\) is prime, \(I_1\), with \(c_{389}=1\).
- **Isogeny class.** The class has size 1.
- **Manin constant.** It is prime to every odd \(q\), since \(N\) is squarefree (Mazur).
- **Surjectivity.** Each \(q\) has a Frobenius \(\ell\) with \(a_\ell^2-4\ell\) a nonsquare mod \(q\), so \(\bar\rho\) is irreducible. A semistable curve with \(q\ge7\) and irreducible \(\bar\rho\) has surjective \(\bar\rho\) (Serre). My earlier `surj_389.log` also has explicit Serre witnesses for every \(5\le q\le400\).

| \(q\) | \(a_q\) | \(\#E(\mathbf F_q)\) | Type | Frobenius witness \((\ell,a_\ell^2-4\ell\bmod q)\) |
|---:|---:|---:|---|---|
| 17 | −6 | 24 | ordinary, nonanomalous | (5, 6) |
| 19 | 5 | 15 | ordinary, nonanomalous | (2, 15) |
| 23 | −4 | 28 | ordinary, nonanomalous | (2, 19) |
| 29 | −6 | 36 | ordinary, nonanomalous | (3, 21) |
| 31 | 4 | 28 | ordinary, nonanomalous | (2, 27) |

### Certificates

**Scan rule.** The deep-dive's rule was fixed before any sum was computed: test admissible pairs in increasing order of the larger factor, then the smaller factor, and stop at the first nonzero residue. At every \(q\) the very first pair, the two smallest admissible primes, is nonzero. No zero pair was skipped.

| \(q\) | \(\ell_1\) | \(\ell_2\) | \(g_1,g_2\) | \(E(\mathbf F_{\ell_1}),E(\mathbf F_{\ell_2})\) | \(\dim E(\mathbf F_{\ell_i})[q]\) | \(n\) | Exact \(D_n\) | \(D_n\bmod q\) | \(\bar\delta_n=D_n/2\bmod q\) |
|---:|---:|---:|---|---|---|---:|---:|---:|---:|
| 17 | 1,667 | 5,237 | 2, 3 | \(\mathbf Z/1649,\ \mathbf Z/5151\) | 1, 1 | 8,730,079 | −455,596 | 4 | 2 |
| 19 | 2,243 | 3,877 | 2, 2 | \(\mathbf Z/2261,\ \mathbf Z/3781\) | 1, 1 | 8,696,111 | −160,090 | 4 | 2 |
| 23 | 1,289 | 3,727 | 6, 3 | \(\mathbf Z/1265,\ \mathbf Z/3634\) | 1, 1 | 4,804,103 | 269,830 | 17 | 20 |
| 29 | 12,007 | 18,329 | 13, 3 | \(\mathbf Z/11861,\ \mathbf Z/18357\) | 1, 1 | 220,076,303 | 4,765,778 | 5 | 17 |
| 31 | 2,791 | 9,859 | 6, 2 | \(\mathbf Z/2883,\ \mathbf Z/9982\) | 1, 1 | 27,516,469 | −1,541,380 | 2 | 1 |

All ten groups are cyclic, so every Frobenius-fixed space is one-dimensional, and no pair needed the "where needed" exclusion. In every certificate factor \(v_q(\ell-1)=1\). In every certificate factor but one, \(v_q(\ell+1-a_\ell)=1\). The exception is \(\ell=2791\) at \(q=31\), where it is 2 (\(\#E=3\cdot31^2\)). So each \(n\) lies in \(\mathcal N_1\) but not \(\mathcal N_2\), and \(\bar\delta_n\) is Kim's derivative reduced mod \(q\).

**Checks on each certificate** ([kurihara_pairs.json](../verified_data/kurihara_length2/kurihara_pairs.json), [direct_check.json](../verified_data/kurihara_length2/direct_check.json)):

| Check | Result |
|---|---|
| Direct PARI recomputation: every unit \(a\bmod n\) by `mseval`, logs from `znprimroot` tables built in GP; no Manin table, continued fractions or numba code | **5/5 full \(q\times q\) integer bin matrices identical**; the same \(D_n\) |
| \(\sum_{i,j}B_{ij}=0\) exactly (\(L(E,1)=0\)) | 5/5 |
| Constant and both linear moments \(\equiv0\bmod q\) (order \(\ge2\)) | 5/5, and 140/140 over all computed pairs |
| Integer norm relation: the \(\ell_i\)-marginal with full logs equals \((a_{\ell_j}-\sigma_{\ell_j}-\sigma_{\ell_j}^{-1})\) applied to the singleton bins at \(\ell_i\), in both directions, exact integers | **10/10** (sign \(+\)) |

## 2. All pairs among the first eight admissible primes

I computed all 28 pairs among the first eight admissible primes at each \(q\), 140 pairs in total, with \(n\) up to \(4.15\cdot10^9\). Kolyvagin-system theory gives a prediction that does not involve modular symbols. If \(\mathrm{Sel}_q=\langle P,Q\rangle\), then \(\bar\delta_{\ell_1\ell_2}\ne0\) exactly when the localization \(\mathrm{Sel}_q\to E(\mathbf F_{\ell_1})/q\oplus E(\mathbf F_{\ell_2})/q\) is an isomorphism. Here both targets are lines. To test it, I computed \(\lambda_X(\ell)\in\mathbf F_q\), the image of \(X=P,Q\) in the cyclic line \(E(\mathbf F_\ell)/q\), with PARI `elllog` ([local_images.gp](../verified_data/kurihara_length2/local_images.gp)). The determinant \(\lambda_P(\ell_1)\lambda_Q(\ell_2)-\lambda_Q(\ell_1)\lambda_P(\ell_2)\) is defined up to a unit, so its vanishing is canonical.

| \(q\) | Pairs | \(\bar\delta=0\) | \(\det=0\) | Agreement |
|---:|---:|---:|---:|---:|
| 17 | 28 | 4 | 4 | 28/28 |
| 19 | 28 | 2 | 2 | 28/28 |
| 23 | 28 | 2 | 2 | 28/28 |
| 29 | 28 | 1 | 1 | 28/28 |
| 31 | 28 | 1 | 1 | 28/28 |
| **Total** | **140** | **10** | **10** | **140/140** |

In \(\mathbf P^1(\mathbf F_q)\), normalized as \([\lambda_P:\lambda_Q]=[1:x]\), the two primes of every vanishing pair have the same slope \(x\):

| \(q\) | Vanishing pairs and common slope \(x\) |
|---:|---|
| 17 | \((5237,7243)\): 8; \((11867,17783)\), \((11867,27847)\), \((17783,27847)\): 3 |
| 19 | \((8969,22307)\): 7; \((15467,19609)\): 2 |
| 23 | \((5659,6073)\): 19; \((9293,18493)\): 8 |
| 29 | \((20011,55217)\): 24 |
| 31 | \((9859,19717)\): 18 |

At \(q=17\) three primes share slope 3, and all three pairs among them vanish, as the rule requires. Ten zeros in 140 pairs is about the \(1/q\) rate expected of a random line.

I also tested whether the ratio \(\bar\delta/\det\) factors as \(f(\ell_1)g(\ell_2)\). It does not: the rank-one test fails at every \(q\). So these data identify no canonically normalized leading unit. The rule fixes only *which* derivatives vanish. The leading-unit question stays open. [analysis.json](../verified_data/kurihara_length2/analysis.json)

## 3. Tame split-prime witnesses at q = 139 and 149

### The implication used

The board's audited Ota–Rubin and Bullach–Honnor implication covers good \(q>3\) of either reduction type. It is: if an eligible split prime \(r\) has \(h_r\ne0\), then \(\dim\mathrm{Sel}_q=2\), so \(\Sha(E/\mathbf Q)[q^\infty]=0\) ([supersingular_ota_sweep.md](supersingular_ota_sweep.md), [ota_rubin_audit.md](ota_rubin_audit.md)). Castella–Sano is not used here. For ordinary \(q\) in this range, Stein–Wuthrich Thm 12.3 already gives the arithmetic conclusion, so the witness is an independent certificate. The definitions are those of the sweep:

- **Eligible.** \(r\) prime, \(2q^2\mid r-1\), and both invariant factors of \(E(\mathbf F_r)\) divisible by \(q\).
- **Moment.** \(h_r=\sum_j\binom{j}{2}S_j\bmod q\), with \(S_j=\sum_{-\log_g a\equiv j}M^+(a/r)\) and \(g\) the least primitive root.

### Search for eligible r

I scanned the progression \(r=1+2q^2k\) completely through \(r\le1.004\cdot10^{13}\), in 2,000,000-step blocks with GP `ellap` and `ellgroup` ([rsearch.py](../verified_data/kurihara_length2/rsearch.py)). The block receipts record the prime counts, trace checksums and every hit. The search recovers the known witnesses \(r=38711\) at \(q=7\) and \(r=354{,}132{,}545{,}293\) at \(q=107\).

| \(q\) | Progression primes tested | Eligible \(r\le10^{13}\) | Smallest eligible \(r\) | \(E(\mathbf F_r)\) |
|---:|---:|---:|---:|---|
| 139 | 18,124,638 | 11 | **611,181,424,853** | \(\mathbf Z/4396980745\times\mathbf Z/139\) |
| 149 | 15,745,339 | 4 | **1,042,156,455,871** | \(\mathbf Z/3497165888\times\mathbf Z/298\) |

The expected count is about \(\#\{\text{progression primes}\}/|\mathrm{SL}_2(\mathbf F_q)|\), which gives 6.8 and 4.8. Hit lists: [rsearch_q139.jsonl](../verified_data/kurihara_length2/rsearch_q139.jsonl), [rsearch_q149.jsonl](../verified_data/kurihara_length2/rsearch_q149.jsonl).

### Moment computation and checks

The exact sum has about \(r/4\) terms. The plus symmetry pairs \(a\) with \(-a\). The Fricke reflection pairs \(a\) with \(-(389a)^{-1}\), that is, exponent \(k\mapsto c-k\) with \(c=(r-1)/2-\log_g389\). Each orbit representative is evaluated by the Manin continued-fraction trick. The Euclidean quotient is estimated in double precision and corrected in integers. Work is checkpointed in 64 superblocks ([mslib.py](../verified_data/kurihara_length2/mslib.py), [run_witness.py](../verified_data/kurihara_length2/run_witness.py)).

**Calibration on board rows** ([calibrate_witness.json](../verified_data/kurihara_length2/calibrate_witness.json)):

- **Exact bins.** For 10 rows from \((5,13001)\) to \((31,280446709)\), the plain half-group sum and the Fricke-reduced sum give identical exact bin vectors. The rows cover all three fixed-point cases.
- **Board values.** All 10 reproduce the board's \(h_r\), including \(h=0\) at \((5,13001)\).
- **Driver test.** The full driver at \((71,28881149251)\) gives \(h=17\) and \(\log_2389=5{,}978{,}685{,}547\), matching the project's GPU receipt.

**Results** ([witness_q139_r611181424853.json](../verified_data/kurihara_length2/witness_q139_r611181424853.json), [witness_q149_r1042156455871.json](../verified_data/kurihara_length2/witness_q149_r1042156455871.json)):

| \(q\) | \(r\) | \(a_r\) | \(g\) | \(\log_g389\) | `mseval` spot checks at \(r\) | Fricke partners | \(\sum S_j\) | Constant, linear | \(h_r\bmod q\) | Time |
|---:|---:|---:|---:|---:|---|---|---:|---|---:|---:|
| 139 | 611,181,424,853 | 1,101,299 | 2 | 396,632,438,152 | 1500/1500 | 200/200 | 0 | 0, 0 | **57** | 62 min |
| 149 | 1,042,156,455,871 | 1,021,248 | 3 | 865,941,937,056 | 1500/1500 | 200/200 | 0 | 0, 0 | **126** | 76 min |

The spot checks compare the numba evaluator, with both exact and float-estimated division, against PARI `mseval` on 1,500 random numerators at the actual \(r\). The Fricke-partner check confirms \(M^+(g^k/r)=M^+(g^{c-k}/r)\) with PARI on 200 random \(k\). The exact integer bin sum is 0, and the constant and linear moments vanish mod \(q\), as rank two requires.

**Limits of the check.** I did not run a second full summation with a different evaluator at these \(r\). The witness rests on one exact pass of a kernel validated on 11 board rows and on these spot checks. The run of 15 eligible \(r\) through \(10^{13}\) gives further witnesses if a cross-auditor wants a different \(r\).

## 4. Note added to the deep-dive

I added a dated, signed clarification to [uniformity_lemma_deepdive.md](uniformity_lemma_deepdive.md) after the Burns–Kurihara–Sano link in step 2. It says that BKS Thm 1.1 assumes BSD, including finiteness of \(\Sha\), and Generalized Perrin-Riou. It also says that their Hypothesis 2.2, \(p\nmid\prod\#E^{\rm ns}(\mathbf F_\ell)\), *appears to* exclude every eligible \(r\), since \(q^2\mid\#E(\mathbf F_r)\). So the scalar \(b_{q,r}\) is not supplied by BKS. The hedge stays because I checked arXiv:2103.11535v1, not the published *IMRN* text. The note changes none of Codex's text.

## Scope

- **Certified computations.** The ten nonzero residues: \(\bar\delta_{\ell_1\ell_2}\) at \(q=17\)–\(31\), and \(h_r\) at \(q=139,149\). They are exact integer computations, checked as described.
- **Deductions.** \(\Sha[q^\infty]=0\) at 17–31 rests on Kim Thm 1.8. At 139 and 149 it rests on the board's Ota–Rubin and Bullach–Honnor implication, with Bullach–Honnor arXiv:2511.07203v1 a preprint. All are fixed-prime statements.
- **Open.** The cofinite length-two nonvanishing and the singleton exact-unit \(-2\) lemma remain open; nothing here bears on them. The zero-pattern rule of §2 is observed, not proved.
- **Not done.** No supersingular prime beyond 107 was tested. 599 is infeasible by this method.

## Replay

From `verified_data/kurihara_length2/`, with `GP` set to the PARI/GP 2.19.1 executable. Python 3.13 with numba 0.68 and numpy 2.5.

~~~sh
gp -q manin_table.gp > manin_table.txt          # 390-entry plus Manin table + 4000 mseval controls
gp -q hypotheses.gp > hypotheses.log
python kurihara.py --gp $GP --anchors --q 17 19 23 29 31 --extra 8   # scan, certificates, norm relations, 140 pairs
python direct_check.py --gp $GP --workers 24     # direct PARI bins for the five certificates
python run_local_images.py $GP                   # images of P, Q in E(F_l)/q -> local_images.log
python analyze.py
python rsearch.py --gp $GP --q 139 --kmax 260000000 --workers 24
python rsearch.py --gp $GP --q 149 --kmax 226000000 --workers 24
python calibrate_witness.py $GP
python run_witness.py --gp $GP --q 71  --r 28881149251 --superblocks 4
python run_witness.py --gp $GP --q 139 --r 611181424853
python run_witness.py --gp $GP --q 149 --r 1042156455871
~~~

All code is new and imports nothing from other `verified_data/` directories. The only shared inputs are the curve, PARI's canonical plus eigensymbol, and the conventions of the board documents. Hardware: 32 logical cores, Windows 11.
