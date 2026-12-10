# The exceptional prime 16231 for the elliptic curve 389a1

This repository contains the computation behind one claim:

> For the rank-two elliptic curve E = 389a1 (y² + y = x³ + x² − 2x), the 16231-part of the Tate–Shafarevich group is trivial: Sha(E/Q)[16231] = 0.

Stein and Wuthrich proved Sha(E/Q)[p] = 0 for every good ordinary prime p < 48859 except p = 16231 ([Math. Comp. 82 (2013)](https://doi.org/10.1090/S0025-5718-2012-02649-4), Thm. 12.3). At that prime the p-adic regulator is divisible by p, so their bound needs the quadratic coefficient c₂ of the p-adic L-function modulo p² instead of modulo p. They estimated the direct computation at several CPU-years (Rem. 12.4).

The computation here gives **c₂ ≡ 9534·p (mod p²)**. With v_p(R_γ) = 1, the bound in Stein–Wuthrich gives v_p(#Sha[p^∞]) ≤ 1 − 1 = 0.

**Status:** preprint, not peer reviewed. No specialist has checked the argument yet. Corrections are very welcome.

- Preprint: [doi.org/10.5281/zenodo.24754589](https://doi.org/10.5281/zenodo.24754589) (always the latest version; v2 is [10.5281/zenodo.25027350](https://doi.org/10.5281/zenodo.25027350))
- Paper source: [`paper/sha389_p16231_focused.tex`](paper/sha389_p16231_focused.tex) (the version submitted to Mathematics of Computation; section numbers below refer to it)
- Author: Gage Selmes, independent researcher, North Vancouver, BC. Not a professional mathematician. See [How AI was used](#how-ai-was-used).

## How the computation works

A direct evaluation is a Riemann sum over about p³ ≈ 4.3 × 10¹² modular symbols. The paper (Section 3) reduces this in two steps:

1. Expand the integrand to first order on each disc of depth two. This leaves about p²/2 parent discs, each with a correction term S_b = Σ t · s((b/p² + t)/p) needed only modulo p.
2. Evaluate each S_b through precomputed Hecke rows of the 390 Manin symbols of level 389: a table of 390·p entries, built once.

The cost is one continued-fraction expansion per unit class modulo p², plus table lookups. The full run takes about 1.5 minutes on two cores.

## Reproduce it

Requirements: Python 3.10 or later (tested with 3.13), a C compiler (`clang` or `cc`), and PARI/GP for the rebuild and control steps (tested with 2.15.4 and 2.19.1). The commands below were tested on Linux. On Windows, use `python` and give the full path to `gp.exe`.

```sh
cd verified_data/prime16231

# 1. The main result, from the shipped row table (about 1.5 min on 2 cores)
python3 -B quadrature.py 16231 --workers 4 --output replay_16231.json
```

Expected fields: `coarse = 34442182`, `correction_mod_p = 7412`, `weighted_sum_mod_p2 = 154746354`. Note that 154746354 = 9534 × 16231.

```sh
# 2. Rebuild the row table from the curve with PARI/GP, then rerun (about 45 s more)
python3 -B build_rows.py 16231 --gp "$(command -v gp)" --outdir rebuilt
sha256sum rebuilt/rows_16231.bin
# expected: cdb6a02398f294b7f9f0664820bed195fc386aa07761f6530431ad600dbb178b
python3 -B quadrature.py 16231 --cache rebuilt/rows_16231.bin --output replay_rebuilt.json

# 3. Controls at small primes (seconds each)
python3 -B quadrature.py 5  --output replay_5.json    # expect 24
python3 -B quadrature.py 11 --output replay_11.json   # expect 42
python3 -B quadrature.py 23 --output replay_23.json   # expect 511
gp -fq quadrature_controls.gp    # direct depth-three sums; ends with PASS

# 4. Checks that use only PARI and Sage built-ins, none of this project's code
gp -fq external_checks.gp
python3 sage_comparison.py      # needs Sage, or passagemath-schemes, -eclib and -graphs; about 25 s
```

[`REPRODUCE.md`](REPRODUCE.md) has the full replay, including the second implementation and the input audits.

## What has been checked

| Check | What it rules out | Uses project code? |
|---|---|---|
| Two implementations (Python/C and C#) with different digit formulas and accumulation code give the same c₂ | Errors in one implementation's summation | Yes. Both share the Manin table and the Hecke identity |
| Row table rebuilt from the curve under PARI 2.15.4 on Linux, byte-identical to the original | A corrupted or platform-specific table | Partly. The build script is project code, the symbols come from PARI's `mseval` |
| At p = 5, 11, 23, the Hecke-row method matches a direct depth-three sum of modular symbols | Errors in the depth reduction (Lemma 3.1) and the Hecke-row step | Partly. The direct sum is a short GP script |
| At p = 5, 11, 23, the method matches PARI's overconvergent modular symbols (`mspadicseries`) | Normalization or convention errors (period, generator, branch) | No. PARI built-in, a different algorithm |
| At p = 5, 11, 23, the method matches Sage's `padic_lseries` (eclib modular symbols, exact match; Sage's native symbols give exactly half, the expected period factor 2) | Normalization errors, and bugs shared with PARI | No. Sage built-in |
| At p = 16231, PARI's `ellpadicregulator` gives (1 − 1/α)² R_γ = 9534p + O(p²), exactly the c₂ computed from modular symbols | A wrong second digit. If c₂ were wrong, matching this by chance has probability about 1/16231 | No. PARI built-in, using heights and not L-values |

The last check is the strongest single piece of evidence. The two sides of the p-adic BSD formula were computed by unrelated methods, and they agree in the exact digit the proof needs. This is evidence, not part of the proof, because it assumes #Sha = 1.

## What has not been checked

- No human specialist has reviewed the argument.
- The project code was written with AI assistance. The two internal implementations share the same modular symbol table and Hecke identity, so they are not fully independent of each other.
- The theorems used (Kato's divisibility, Stein–Wuthrich Thm. 6.1 and Prop. 7.2) are applied, not re-proved. Their hypotheses are checked in the paper, Sections 2 and 3.6.
- PARI's overconvergent code cannot reach p = 16231 directly. It would build a modular symbol space at level 389·p with a dense matrix of about 8 TiB.

## Related work

J. A. Kasa's repository [jaknewman/bsd-389a1-p16231-computational-certificate](https://github.com/jaknewman/bsd-389a1-p16231-computational-certificate), begun in October 2026, also treats p = 16231 for 389a1. It reports the same residue c₂ ≡ 9534·p (mod p²), assembled from archived large-scale computations with a different decomposition of the sum, and describes its conclusion as conditional pending review. To the author's knowledge, this project was carried out without reference to that repository, and the two repositories share no code or data. The agreement of the two residues is further evidence for the result.

## Where to look in the paper

- Section 2: the bound from Stein–Wuthrich and the image lemma.
- Section 3.2: normalization (period, generator, branch, unit root, sign) and why the residue is exact modulo p².
- Section 3.3: the reduction from depth three to depth two (Lemma 3.1). This is the step most worth checking.
- Section 3.4: the Hecke-row evaluation.
- Section 3.6: the proof at 16231, with all valuations.

## Repository layout

For reviewing the 16231 result you only need:

- `paper/`: the preprint and its source
- `verified_data/prime16231/`: code, row tables, logs and receipts for this computation
- `REPRODUCE.md`, `REVIEWER_GUIDE.md`, `CLAIMS.md`

Files such as `AGENTS.md`, `CLAUDE.md`, `GEMINI.md`, `BOARD.md`, `ledger.jsonl`, `ledger_queue/` and `BSD_Parallel_Prompt_Pack/` are working files for the AI agents that ran the project. They are kept for transparency but are not needed to check the result. The other folders in `verified_data/` hold work on other primes and curves.

## How AI was used

The code, the computations and drafts of the paper were produced with AI coding assistants (OpenAI Codex, Anthropic Claude and Google Gemini), directed by the author. Results were cross-checked between agents with separately written code. The checks marked "No" in the table above do not depend on that code. The author takes full responsibility for the content.

## Reporting a problem

Please open an issue, or email gageselmes@gmail.com. Pointing out an error is as useful as confirming the result.
