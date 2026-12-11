# SS-8: final sign-off receipts for `paper/sha389_p16231.tex`

Report: [`synthesis/ss_389a_theory_claude_audit.md` §8](../../synthesis/ss_389a_theory_claude_audit.md). PARI/GP 2.19.1.

## Primary sources read in SS-8

Each source was machine-parsed with the firecrawl pdf parser. All of them closed an item that had been cited but not read.

| Item | Source | Location | What it says (paraphrase) |
|---|---|---|---|
| Mazur 1978, Cor. 4.1 | Invent. Math. 44 (1978) 129–162, scan hosted at math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf | §4(a), "The constant c of a strong Weil curve" | For a strong Weil curve, c is a unit in Z[1/2m], where m is the largest square dividing N. Cor. 4.2: if N is square-free, c is a power of 2. |
| Stein–Wuthrich, Prop. 7.2 | Math. Comp. 82 (2013), AMS published PDF | §7, "The Main Conjecture" | For p ≥ 5, ρ̄_p is surjective if and only if ρ_p is (proof: references in GJP09 §2.1). Also re-read: Thm 6.1, Thm 7.3, Thm 12.3, Rem. 12.4, Thm 1.1, all as cited in the paper. |
| Serre, *Abelian ℓ-adic representations*, IV-23, Lemma 3 | Benjamin 1968 text, McGill course copy (math.mcgill.ca/darmon/courses/18-19/gs/serre-mcgill.pdf) | Ch. IV §3.4, "Proof of the main lemma of 3.1" (TOC: IV-23) | A closed subgroup of SL(2, Z_ℓ) that maps onto SL(2, F_ℓ) is all of SL(2, Z_ℓ) when ℓ ≥ 5. The proof is induction on n by ℓ-th powers. |
| Sprung, J. Number Theory 132 (2012) | Published JNT PDF (sciencedirect S0022314X12000224) | Thm 1.2, Thm 1.4, Thm 7.14, Thm 7.16, Rem. 6.16 | The numbering matches arXiv v2, which was read in SS-6. In Thm 7.16, n = 0 when ρ is surjective, and the 1/X factor applies only for ♯, η ≠ 1. Rem. 6.16 gives log♯_α = log⁺_p for odd p. |
| Cremona tables, c_E | ecdata `opt_man/opt_man.00000-09999` | rows for the 18 classes | All 18 rank-two classes with N ≤ 1000 have one curve each, optimality code 1, Manin constant 1. See [cremona_opt_man_rows.txt](cremona_opt_man_rows.txt); all 18 models match `sw_exclusions/curves.json`. |

Not read, and no longer cited for a number: Kobayashi 2003, Prop. 8.7. It was dropped from the paper. Kobayashi Thm 9.3 stays, as Iovita–Pollack Thm 6.8 and Kim 2013 (proof of Cor. 3.15) cite it.

## p = 389: independent recomputation

The split multiplicative case is §`sec:389` of the paper. Before SS-8 its three residues had been checked only through Codex's `verify_evidence.py`.

[p389_recompute.gp](p389_recompute.gp) / [.log](p389_recompute.log):
- Level-389² Riemann sum of the connected-period symbol (μ(a + pⁿZ_p) = λ(a/pⁿ), U_p-eigenvalue a₃₈₉ = +1).
- Result: c₀..c₄ ≡ (0, 0, 0, **355**, 51) mod 389 in the full-period normalization.
- PARI Tate parameter: ord(q) = 1, normalized multiplier log_p(q)/(ord(q)·log_p(1+p)) ≡ **191**.
- `ellpadicregulator(E,389,4,[(0,0),(1,0)])` = 232·389² + …, so R_γ ≡ **232**.
- Check: 191 · 232 ≡ 355 (mod 389).

## Probe: 18 rank-two optimal curves, N ≤ 1000 (each run ≤ 90 s)

[probe18.gp](probe18.gp) and [probe18_lite.gp](probe18_lite.gp). Combined output: [probe18_all.log](probe18_all.log). Per-run logs are in [runs/](runs/) and [probe18_chunk1.log](probe18_chunk1.log).

- **Method A** (Antigravity): deg_alg = |⟨x⁺,x⁻⟩| / covol(Φ(H₁^cusp)), compared with `ellmoddegree` = deg/c_E².
  - Ran on 12/18 curves; ratio 1 on all 12.
  - On the 6 composite conductors (664, 718, 794, 817, 916, 944), `mslattice(mscuspidal)` overflowed a 2 GB stack or ran past 90 s. These are recorded as NOT RUN.
- **Method B**: `ellweilcurve` Smith invariants of E's period lattice in the modular-form lattice.
  - [1,1] on 18/18.
  - Every class has size 1, so E is the optimal curve, Λ_E = c_E·Λ_f, and c_E = 1.
- Cremona's `opt_man` table independently gives c_E = 1 on 18/18. It is the only source here that is independent of PARI. Methods A and B are both PARI modular-symbol lattice computations and probably share internals.
- Observation on all 18: md = (2/c∞)·|⟨x⁺,x⁻⟩|. Equivalently, covol = c∞/2 wherever it was computed (12/12).
- **p ∣ Tam at a supersingular prime 5 ≤ p < 1000:** none (0/18). Tam ∈ {1,2,3,4}.
- **c∞ = 1:** 10 curves (433a1, 563a1, 571b1, 643a1, 655a1, 664a1, 681c1, 794a1, 817a1, 944e1). All except 563a1 have a supersingular prime in [5, 1000).
- **563a1** has no supersingular prime 5 ≤ p < 1000.
