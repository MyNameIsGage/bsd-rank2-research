# Frontier: rank-2 Heegner torsion and Selmer isolation (interim, Claude, 1 December 2026)

Status: **interim**. The session hit its usage limit mid-track. Receipts are in `verified_data/frontier_heegner_and_twists/`.

## 1. Codex Round 7 certificates, 48,907-49,003 on 389a1: confirmed

The primes in (48889, 49003] are exactly 48907, 48947, 48953, 48973, 48989, 48991 and 49003. 48893 = 13·3761 is not prime. All seven are good ordinary and nonanomalous (`primes_r7.log`). Every quantity below was recomputed with Claude's own code:

- **c₂** comes from the reduced (Z/p²)^× sum (`c2_mod_q.py`), giving 9368, 38129, 32182, 11833, 30518, 37080, 5142. All seven equal Codex's values.
- **R_γ** from PARI `ellpadicregulator` agrees at two precisions and with Codex. **ε** also agrees, and c₂/(εR_γ) ≡ 1 at all seven primes (`cert_ratio_check.txt`).
- **Saturation** of ⟨(0,0),(1,0)⟩ at each p is certified by two reduction rows with nonzero 2×2 discrete-log determinant (`saturation_r7.log`). This is independent of Codex's rows.
- **Hypotheses:** an irreducibility witness, the I₁ transvection at 389, and trivial Tamagawa and torsion (`reg_eps_*.log`).

**Not yet done:** the 1141a1 counterexample spot-check (q = 5, mixed sum 1955) and the paper/PDF update. `tectonic` is not installed, so the PDF was not rebuilt.

## 2. Hypothesis A

**A-literal (twist-family sifting): [FALSIFIED, structural].** For odd q, Sel_q(E/K) = Sel_q(E/Q) ⊕ Sel_q(E^D/Q). E ≅ E^D over K, so y_K is the same torsion point. Kolyvagin applied to a rank-1 twist E^D (over its own K′) bounds only Sha(E^D)[q]. Twist data never see Sha(E/Q)[q].

**A-derived (Kolyvagin ν = 1 classes): [VERIFIED NUMERICALLY on 389a1].** κ_ℓ is built from Heegner points over ring class fields; the code is `kolyvagin/`.
- **Method.** The minimal polynomial of x(P′) is reconstructed from complex conjugates and agrees exactly at two precisions. Here P′ = Σ c_i σ^i y_ℓ with c_i = i centred mod p; it has the same class as D_ℓ y_ℓ mod pE(K[ℓ]) and is defined over a degree-p subextension. Reductions are then taken at primes r that split, testing membership in pE(F_r).
- **Sanity checks.** y_K and Tr y_ℓ are 0 in C/Λ.
- **D = −7, p = 3, ℓ = 5.** κ₅ ≠ 0: P′ ∉ 3E(F_r) at 5 of 8 split primes, for example r = 53, 653, 659. This independently replicates Jetchev-Lauter-Stein Prop. 3.10. **New observation:** κ₅ = ±Kummer((1,0)), exactly the predicted line ker(E(Q)/3 → E(F₅)/3).
- **D = −7, p = 3, ℓ = 17.** P′ ∈ 3E(F_r) at 8 of 8 primes, so κ₁₇ ≡ 0 mod 3 (numerically).
- **Pre-registered explanation for ℓ = 17, untested.** κ_ℓ ≠ 0 iff ℓ is a core vertex, i.e. loc_ℓ is nonzero on both E(Q)/p and E^D(Q)/p (the parity-swap lemma in each sign eigenspace). For ℓ = 17 this predicts that the E^{(−7)} generator lies in 3E^D(F₁₇). The script `core_vertex.gp` is written but has a bug: it needs the gens from the right `ellrank` output slot.
- **D = −7, p = 5, ℓ = 19.** At 400/800 digits the reconstruction did **not** stabilize. A 1500/2500-digit run was left running (`run_389_p5.log`).

**Consequence and scope.** By Kolyvagin (JLS Thm 3.4), κ₅ ≠ 0 gives Sel_{3^∞}(E/K) coranks (2, 1), so Sha(389a1/K)[3^∞] is finite with no finiteness assumption. Concluding Sha[3] = 0 needs the finer mod-p structure theorem, which is flagged as a dependency to check. This is a fixed-prime replication. It does **not** touch the Uniformity Wall: requiring κ_ℓ ≠ 0 for cofinitely many p is equivalent to the statement itself, the anticyclotomic analogue of the k_min law.

**[CONJECTURE / LEAD].** For 53295337.a1 at q = 3 (Sel dims (4, ·)), every ν = 1 class vanishes, and the minimal Kolyvagin order is max dim Sel^± − 1 = 3, against Kurihara k_min = 4. Untested: the Heegner series needs about 10⁶ terms per digit. a₃ = 0 there, outside W. Zhang's range.

## 3. Hypothesis B (BDP / anticyclotomic second derivative)

Theory only, not computed. At a Heegner K, BDP gives L_p(1) ∝ log²(y_K) = 0 at rank 2, consistent with y_K = 0 above. The Agboola-Castella conjecture (JTNB 33 (2021), Conj. 2.20, which was not read in detail) puts Sha(E/K) × Tamagawa × a derived regulator in the leading term. Its valuation is therefore confounded by the regulator, as R_γ was at 16231. The computable piece is the derived class κ_ℓ of §2.

## Left to do
Fix and run `core_vertex.gp`. Finish p = 5 at ℓ = 19. Run the 2834d1 (Sha 25) Heegner-index control at q = 5. Spot-check 1141a1. Add the seven-prime rows to `paper/rank2_bsd_389a1.tex` (no TeX engine on this machine).
