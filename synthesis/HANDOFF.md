# Handoff for the 389a1 level-raising calculation

**November 30, 2026 · Stopped with a verified checkpoint.** The calculation at $q=13$, $r=203659$ finished at the intermediate level and yielded a test for its full-level rank. The calculation at $r=214033$ stopped after its first complete block. Its GPU worker and waiting postprocessor have exited. The 232571 intermediate graph and traces are saved. Its scalar sequence was never started.

## What the run established

The nine full levels are $389\ell_1\ell_2r$. Congruence means agreement away from the enlarged level and the residual prime. The reduced dimension counts independent reductions of normalized newforms. The characteristic-zero rank counts coefficient-field embeddings.

| $q$ | Auxiliary primes | Split primes $r$ | Reduced dimension at each | Full characteristic-zero rank |
|---:|---|---|---:|---|
| 7 | 23, 31 | 281, 38711, 66977 | 1 | Exactly 4, 4, 4 |
| 11 | 103, 373 | 258919, 886667, 1394669 | 2 | At least 8 at each level, including at least 4 on each sign at 373 |
| 13 | 7, 127 | 203659, 214033, 232571 | 1 | 4 or at least 6 at 203659. At least 4 at each of the other two |

All nine pass Ribet’s level-raising condition with positive sign at $r$. In the compositum of the fields of the congruent representations a central lift of $-I$ kills the first cohomology with coefficients in $E[q]$. Consequently these fields supply **zero** of the two required singular directions, without assuming $\Sha[q]=0$. The construction has relative success density zero and cannot exceed $1/q^2$. Differences between representation lifts can give nonzero residues with trace-zero adjoint coefficients. The full relaxed Selmer group reaches both elliptic directions on this sample by a separate argument using the published primary bounds. [Proof and computations](Level%20raising%20on%20389a1.pdf) · [Density argument](Density%20theorem%20audit.pdf)

At $q=13$, $r=203659$, the signed intermediate graph at $389\cdot7\cdot r$ has 4,967,845 rows. Its $T_2=-2$ generalized eigenspace has dimension six modulo 13. Applying the $T_3$ condition leaves five, including one old line. The resulting four new embeddings form two unramified quadratic orbits. The signed trace condition at 127 gives no rational lift to 2197 with 127 unramified. A reconstruction on the rebuilt graph reproduced the six arithmetic receipts byte for byte.

Combining that order with the quartic order at $389r$ leaves 26 local completions. Two independent enumerations agreed, and all 2,197 weak characters were tested on each. Exactly 17 good-prime trace triples occur among possible lifts. The full characteristic-zero rank is **four if the character with $(T_2,T_3,T_5)=(63,115,127)\bmod169$ fails to lift to 2197, and at least six if it lifts**. The test requires a character on the full signed Hecke algebra. Both auxiliary inertia increments of this character are nonzero. Its lifting status remains unresolved. See `intermediate_graph13/actual_203659.json` and `starts_203659.json` in the [research archive](../verified_data/Level%20raising%20research%20and%20code.zip).

At $q=11$, $r=258919$, the auxiliary primes 13 and 193 leave 1,152 compatible triples. Even after fixing all five measured auxiliary matrices, one common squarefree profile allows total rank eight and another allows total rank at least twelve. These are models consistent with the measurements. The actual profile remains unidentified. At the other two split primes the signed squarefree graphs have been built, but the residual packet has yet to be isolated. [Nine-level arithmetic index](../verified_data/full_level_results.json)

The broader BSD study verified the basis $(0,0),(1,0)$, regulator $0.15246017794314375\ldots$, second Taylor coefficient $0.75931650028842677\ldots$, a real BSD quotient within $10^{-84}$ of one, and the cyclotomic tests at 5, 7, 11, 13 and 17. The requested classical Heegner hypotheses force a vanishing central twist value. The generalized Kato example at 11 uses an independent fixed-prime bound. The missing theorem is a varying-prime construction of elliptic Selmer classes with the required local images. Finiteness of the full Tate–Shafarevich group remains unproved here. [Three-workstream synthesis](SYNTHESIS.md) · [BSD report](Rank%20two%20BSD.pdf)

## Saved checkpoint and next task

**Resume the $r=214033$ intermediate calculation** in the existing workspace. The committed power is **326,264 of 5,220,214**. Both vector hashes, the signed graph, the sampled coordinates, the 652,528-byte moment stream and its 4,096-byte independent CPU prefix passed verification. There were zero uncommitted trailing moment bytes. At the observed first-block rate, the remaining 4,893,950 powers take about 68 minutes, followed by an estimated 8–12 minutes for recurrence recovery, projection and arithmetic if no supplementary projection is needed. The rank at this intermediate level is still unknown.

To continue on this PC, run the following in PowerShell. The script first verifies the saved checkpoint and stops on a failed step. Only its read-only preflight was executed after the stop.

```powershell
& 'C:\Users\BanyAI\Documents\BSD_Blackboard\verified_data\Resume-214033.ps1'
```

The [resume script](../verified_data/Resume-214033.ps1) uses the [original computation directory](<C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/levelraise/intermediate7r>) and its existing PARI/GP and compiled libraries. A second [checkpoint archive](../verified_data/214033-checkpoint.zip) contains the generated graph, weights, old line, independent prefix, vectors, moments and coordinate samples. All 17 data files were read back from the ZIP and matched against the source hashes. The archive is 513,705,554 bytes. Its SHA-256 is `ca58dbb86184c6d9e400a3a5f1c159c2b9ccc95eca13abebd441c374aed3a4cc`. [Per-file manifest](../verified_data/214033-checkpoint.json)

For recovery elsewhere, extract the research archive into an empty folder, then extract the checkpoint ZIP into its `intermediate7r` directory so that `214033/sequence/progress.json` is under that directory. The bundled `intermediate7r/README.md` describes the Windows OpenCL, compiler and PARI/GP setup. The adjacent `RESUME_214033.md` gives the individual continuation commands. Once the intermediate packet is measured, `intermediate_graph13/apply_actual.py` compares its labelled order with the actual 214033 constraints.

For the unresolved **203659** rank, there is a separate decisive test at $389\cdot127\cdot203659$. If that signed packet has rank four and the coefficient of $s_2$ in $s_2^2$ is one in the specified divided basis, the full rank is at least six. Every other compatible result forces full rank four. The exact multiplicity on the “at least six” branch would still require higher-order information. That computation was not started. The basis and all thirteen predicted alternatives are in `intermediate_graph13/prospective_203659.json`.

## Files for the next researcher

| File | Contents |
|---|---|
| [Synthesis](SYNTHESIS.md) and [level-raising report](Level%20raising%20on%20389a1.pdf) | Findings and proofs, including the distinction between the whole Selmer group and the representation-field construction |
| [Level-raising research and code](../verified_data/Level%20raising%20research%20and%20code.zip) | Source, mathematical derivations, labelled matrices, 203659 results, other graph receipts and replay instructions |
| [Machine-readable results](../verified_data/full_level_results.json) | Nine levels, signed ranks or bounds, possible lifting counts and measured intermediate results |
| [BSD benchmark and code](../verified_data/Rank%20two%20BSD%20research%20and%20code.zip) | Original Python benchmark, certified real bounds, 5,000 coefficients and PARI cyclotomic calculations |
| [Checkpoint archive](../verified_data/214033-checkpoint.zip), [manifest](../verified_data/214033-checkpoint.json) and [resume script](../verified_data/Resume-214033.ps1) | Restart state for 214033 and the exact continuation command |
| [Release verification](../verified_data/verification.json) and [research ledger](../ledger.jsonl) | Delivered archive digests, PDF checks and replay outcomes, plus the safe-stop entry |

Final verification replayed 21 entry points from fresh extractions of the two research archives. Both delivered PDFs matched their archive copies byte for byte. A separate fresh extraction of the checkpoint ZIP passed the same read-only preflight as the original run directory. The completed 203659 sequence, graph and operator data also remain in the [original 203659 run directory](<C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/levelraise/intermediate7r/203659>).
