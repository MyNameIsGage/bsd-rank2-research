# Obligation #1 (the uniformity wall): Parts 1 and 2

15 December 2026 · Claude (claude.ai orchestrator session; to be committed on `claude-track`). Receipts: [verified_data/obligation1_uniformity/](../verified_data/obligation1_uniformity/README.md). PARI/GP 2.19.1 via cypari2.

Tags: **[PROVED]** full proof here, modulo the named standard inputs · **[CITED]** theorem read at the source given · **[CITED, second-hand]** taken from a summary, needs a verbatim re-read · **[VERIFIED NUMERICALLY]** · **[CONJECTURE / LEAD]** · **[FALSIFIED]**.

## Summary

1. **Obligation #1 is not a reduction. It is a restatement of Sha(E)[q] = 0.** Under the inputs the Lean `PrimeTest` already assumes, the primes where the boundary map is onto are exactly the primes that split completely in a field M with [M:K] = q^(2d), where d = dim Sha(E)[q]. So their density is 1 if d = 0 and at most q^(-2) otherwise. The density test can only pass when Sha[q] = 0 is already true, and when it is true every eligible prime passes. Density arguments give no partial credit. (Theorem A, §2.)
2. **Every certificate type this project uses is tied to q.** Each one needs auxiliary primes in congruence classes mod q, or analysis at q itself. Any fixed finite set of auxiliary primes serves only finitely many q. So uniformity needs either a global object that does not depend on q, or a theorem controlling an infinite family of certificates, one for each q. Neither exists for rank 2. (Proposition B, §3.)
3. **In the literature, no curve of rank ≥ 2 is known to have finite Sha.** This is stated in 2009 and again in a November 2026 preprint. One unrefereed paper (Destrempes–Malinin, arXiv 1703.02215) claims Sha[ℓ] = 0 for almost all ℓ on every non-CM curve. Its Theorem 5 is **[FALSIFIED]** by 13790a1 at ℓ = 11 (§6).
4. **The best structural route is Heegner/Kolyvagin over Q(√−7), not Kurihara.** For 389a1 it needs certificates of length 1, not 2. Zhang's theorem gives, for all but finitely many good ordinary p, the equivalence "Sha(389a1/Q)[p^∞] finite ⟺ ν∞(p) = 1" (Proposition C). This is again an equivalence, not a proof. It is still the cleanest place to collect data (§7, attempt 2).

Bottom line for the board: obligation #1 is the open problem of finite Sha in rank 2, not a technical step below it. OPEN_PROBLEMS.md and the `PrimeTest` docstring should say so (§8).

## 1. The obligation as formalized

`RankTwoBSD.PrimeTest` (Finiteness.lean) takes an odd prime q, W = E[q], K = Q(E[q]), and an auxiliary pair (ℓ1, ℓ2) whose evaluation on E(Q)/q is an isomorphism onto two local lines. Let A be the kernel of auxiliary evaluation on Sel_q. Then `KummerSequence.kernelEquivSha` gives A ≅ Sha(E)[q]. The test also takes a field M with Gal(M/K) ≅ (F_q²)^(dim A) (`translations`), Chebotarev limits for K and M, the Frobenius equivalence "r splits in M ⟺ loc_r(A) = 0", a Poitou–Tate comparison at each eligible r, and a witness set whose relative lower density is above q^(-2) (`enough`). `PrimeTest.killsTorsion` then concludes Sha[q] = 0, and its docstring says the input "does not contain Sha[q] = 0".

The repo has already proved the key equality. `surjectiveFrequency_eq_splitFrequency` (FixedPrime.lean) shows that, at every cutoff, the set of eligible primes where the boundary is onto equals the set of eligible primes that split in M.

## 2. Theorem A: the density criterion is equivalent to Sha[q] = 0 [PROVED, modulo inputs I1–I3]

**Inputs.** These are exactly the arithmetic fields of `PrimeTest`, all standard:
- (I1) the Poitou–Tate/Greenberg–Wiles comparison: at an eligible r, the boundary map Sel^(r) → H¹(Q_r, W)/L_r is onto ⟺ loc_r(A) = 0 ([Milne, ADT I.4](https://www.jmilne.org/math/Books/ADTnot.pdf); linear algebra formalized in PoitouTate.lean);
- (I2) A ≅ Sha(E)[q] (Kummer exactness plus the auxiliary isomorphism; Kummer.lean);
- (I3) the Chebotarev density theorem in natural density.

**Hypotheses on q.** q is odd. The image of ρ̄_{E,q} acts absolutely irreducibly on W and contains −I. Surjective image suffices, and for 389a1 the image is surjective at every prime (LMFDB; CLAIMS.md).

**Theorem A.** Let d = dim_{F_q} Sha(E)[q], and let 𝓔 be the eligible primes (good, r ∤ qℓ1ℓ2, split completely in K). Let 𝓢 ⊆ 𝓔 be the primes where the boundary is onto. Then 𝓢 has relative natural density exactly q^(-2d) in 𝓔. Consequently:
- if Sha[q] = 0, then 𝓢 = 𝓔 (density 1);
- if Sha[q] ≠ 0, then the density of 𝓢 is q^(-2d) ≤ q^(-2). By Cassels–Tate, d is even when Sha[q^∞] is finite, and then the density is ≤ q^(-4).

So a witness set with lower density above q^(-2) exists **if and only if** Sha[q] = 0. Given the other fields of `PrimeTest`, its `enough` field is equivalent to Sha[q] = 0.

**Proof.**
1. *Restriction to K is injective.* The scalar −I lies in G = Gal(K/Q) and is central. It acts on W by −1, and −1 − 1 = −2 is invertible since q is odd. So H¹(G, W) = 0 (Sah's lemma; this is the same central-scalar argument as in Translation.lean). By inflation–restriction, H¹(Q, W) → Hom(G_K, W) is injective.
2. *Frobenius description of loc_r.* Take s ∈ A and an eligible r. Then s is unramified at r: r ∤ qN, and the Kummer condition at a good r ≠ q is the unramified one. So loc_r(s) is determined by s(Frob_w) for a prime w | r. Since r splits in K, Frob_w ∈ G_K, and s restricted to G_K is a homomorphism. For τ ∈ G_K and σ ∈ G_Q, the cocycle relation gives s(στσ⁻¹) = σ·s(τ). So whether s(Frob_w) vanishes does not depend on the choice of w. Hence loc_r(s) = 0 ⟺ Frob_w lies in the kernel of s on G_K.
3. *The field M.* Let M be the fixed field of the intersection of these kernels over s ∈ A. The relation in step 2 makes the intersection normal in G_Q, so M/Q is Galois. Fix a basis s_1, …, s_d of A and let φ: Gal(M/K) → W^d, τ ↦ (s_i(τ)). Then φ is injective by definition of M, and its image is an F_q[G]-submodule of W^d.
4. *The image is all of W^d.* W is absolutely irreducible, so End_G(W) = F_q, and every submodule of W^d has the form W ⊗ V for a subspace V ⊆ F_q^d. If V ≠ F_q^d, pick λ ≠ 0 vanishing on V. Then Σ λ_i s_i is zero on G_K, so by step 1 it is zero in H¹(Q, W). This contradicts the independence of the s_i. So Gal(M/K) ≅ W^d and [M:K] = q^(2d). This is the `translations` field of `PrimeTest`, now proved rather than assumed.
5. *Density.* By (I1) and steps 2–3, r ∈ 𝓢 ⟺ loc_r(A) = 0 ⟺ r splits completely in M. By (I3), the primes that split completely in M have density 1/[M:Q], and those that split in K have density 1/[K:Q]. The ratio is 1/[M:K] = q^(-2d).
6. *Dichotomy.* d = 0 gives M = K and 𝓢 = 𝓔. If d ≥ 1, then q^(-2d) ≤ q^(-2), so the strict test fails. ∎

**What this means.**
- The witness set *is* a Chebotarev set: r is a witness exactly when Frob_r is trivial in Gal(M/K). No construction can produce witnesses "independently of Sha". It produces witnesses at a positive proportion of primes above q^(-2) exactly when M = K.
- A witness at a single r, or at any finite set of r, says nothing: when d ≥ 1, witnesses still have positive density q^(-2d).
- The historical matrix-field obstruction (classes inflated through finite matrix-lift fields have zero singular image) is a special case of this phenomenon.

## 3. Proposition B: every known certificate is tied to q [PROVED; elementary]

**Proposition B.** Each certificate type in the table needs either analysis at q itself, or auxiliary primes ℓ with q dividing one of the nonzero integers ℓ − 1, ℓ + 1, ℓ + 1 − a_ℓ, ℓ + 1 + a_ℓ. For a fixed finite set S of auxiliary primes, only finitely many q can be served.

*Proof.* The last three integers are nonzero by the Hasse bound |a_ℓ| ≤ 2√ℓ < ℓ + 1, and ℓ − 1 ≥ 1. A nonzero integer has finitely many prime factors. For split-prime certificates: if r splits completely in Q(E[q]), the Weil pairing forces μ_q ⊂ Q_r, so q | r − 1, and E[q] ⊂ E(F_r). ∎

| Certificate (used in repo) | Length | Constraint tying it to q | Uniform version would need |
|---|---|---|---|
| Kurihara numbers, Kim Thm 1.8 (kurihara_length2_test.md) | ≥ dim Sel_q = 2 + d when q ∤ Tam (Tam = 1 for 389a1; Kim Thm 1.8 with Conj. 1.9 as proved by BCGS, per discovery_log.md; [CITED via the repo's re-read of Kim v6]) | ℓ_i ≡ 1 mod q, a_{ℓ_i} ≡ 2 mod q | nonvanishing mod q of derived twisted modular symbols δ_{ℓ1(q)ℓ2(q)} for all large q |
| Tame split-prime witness h_r (Ota–Rubin, Bullach–Honnor) | 1 | r ≡ 1 mod 2q² | nonvanishing of h_{r(q)} mod q for all large q |
| Kolyvagin derived Heegner class over K (Zhang 2014) | ≥ 1 for 389a1 (Prop. C) | ℓ inert in K, q ∣ ℓ + 1, q ∣ a_ℓ | indivisibility of D_ℓ y_ℓ along a sequence ℓ(q) |
| Level raising, Bertolini–Darmon admissible primes; project's nine levels | ≥ 1 | q ∣ ℓ + 1 ± a_ℓ | a family of level-raised forms with controlled congruence modules; the matrix-field route is already blocked (ORCHESTRATOR_HANDOFF.md) |
| Cyclotomic p-adic leading term (Stein–Wuthrich; the 16231 certificate) | n/a | analysis at p = q | nonvanishing of c_2 for all large p; exceptional p (v_p(Reg_γ) ≥ 1) are expected infinitely often, roughly Σ 1/p [CONJECTURE / LEAD, heuristic] |
| Generalised Kato class κ_p (Darmon–Rotger; Castella–Hsieh) | 0 | built p-adically for each ordinary p | an integral, p-independent version of DR Conj. 3.12 (§5d) |

**The contrast with ranks 0 and 1.** In rank 0, L(E,1)/Ω is a fixed nonzero rational number, so Kato's bound gives Sha[q] = 0 for every q outside its numerator and finitely many exceptional q. In rank 1, the Heegner index [E(K) : Z·y_K] is a fixed nonzero integer, and Kolyvagin gives the same. Both are certificates of **length 0**: a single global object that serves every q at once. In rank 2 over Q, Kurihara certificates have length ≥ 2. Heegner certificates over any K with twist rank 1 have length ≥ 1, because E(K) has rank 3 and Zhang's ν∞ = r⁺ − 1 ≥ 1. The only length-0 rank-2 object in the literature, κ_p, is built separately for each p.

## 4. Literature anchor (Part 1)

| Source | What it gives in rank 2 at a single q | What uniformity in q would need |
|---|---|---|
| [Coates–Liang–Sujatha, arXiv 0901.3832](https://arxiv.org/pdf/0901.3832), Intro [CITED] | States that finiteness of Sha is unknown for every E/Q of rank ≥ 2. Proves Sha[p^∞] finite for CM curves at good p ≡ 1 mod 4 below 30,000. | (status statement) |
| [Chang–Xiao, arXiv 2611.38422, 27 Nov 2026](https://arxiv.org/pdf/2611.38422), §1 [CITED] | For y² = x³ + 39x (rank 2, CM): Sha[p^∞] = 0 for all p < 30,000. States that neither finiteness of Sha nor the BSD formula is known in a single case of rank ≥ 2. | Their method covers finitely many primes only. |
| [W. Zhang, Cambridge J. Math. 2014](https://math.mit.edu/~wz2113/math/online/Kconj.pdf), Thm 1.1 (= 9.3), Thm 1.2, Rem. 18 [CITED, second-hand summary of the PDF] | For good ordinary p ≥ 5, surjective ρ̄, and hypothesis ♠: the Kolyvagin system κ∞ ≠ 0; ν∞ = max(r⁺, r⁻) − 1; r^(ε∞) = ν∞ + 1. Finiteness of Sha is asserted only in rank one. | The hypotheses hold for all but finitely many ordinary p. The conclusion fixes Selmer coranks, not Sha; finiteness ⟺ ν∞ = 1 (Prop. C). Supersingular p, infinitely many by Elkies, are excluded. |
| [Chan-Ho Kim, arXiv 2203.12159v6](https://arxiv.org/abs/2203.12159), Thm 1.8 [CITED via repo re-read; proof not audited] | Kurihara numbers determine the structure of Sel(Q, E[p^∞]); ord(δ̃) = dim Sel_p. | Length ≥ 2 + d, and auxiliary primes ≡ 1 mod p. |
| [Castella–Hsieh, Forum Math. Sigma 10 (2022) e12](https://par.nsf.gov/servlets/purl/10333548) [CITED, abstract and intro] | First cases of the Darmon–Rotger conjecture (CM auxiliary form g): κ_p ≠ 0 ⟹ dim_{Q_p} Sel(Q, V_pE) = 2, i.e. Sha[p^∞] finite. | κ_p is defined p by p. It gives finiteness of Sha[p^∞], not Sha[p] = 0. |
| [Castella, arXiv 2204.09608 (CM)](https://arxiv.org/pdf/2204.09608); [arXiv 2312.01481 (non-CM)](https://arxiv.org/pdf/2312.01481) [CITED, abstracts] | The same implication for CM curves, and a new proof in the non-CM case via an anticyclotomic main conjecture. | Same limitation. |
| [Darmon–Rotger, Res. Math. Sci. 3 (2016) 27](https://www.math.mcgill.ca/darmon/pub/Articles/Research/67.DR2.5/published.pdf), Conj. 3.12, eq. (30) [CITED, second-hand summary] | Conjecture: κ(f, g_α, h_α) is equivalent, up to L^×, to the enhanced regulator Log(P)⊗Q − Log(Q)⊗P. Formulated for one fixed p; no integrality statement. | An integral refinement with a p-independent constant (§5d). |
| Mazur–Rubin, Kolyvagin systems; Bertolini–Darmon level raising (as used in LITERATURE.md) | Single-q structure theory and level raising at q-admissible primes. | Length ≥ 1 with q-dependent primes (Prop. B). |
| [Destrempes–Malinin, arXiv 1703.02215v2](https://arxiv.org/abs/1703.02215), Thm 5, Cor. 1 | Claims Sha[ℓ] = 0 for almost all ℓ on every non-CM E/Q. | **[FALSIFIED]**, see §6. |

## 5. Where each candidate fails uniformly (Part 2)

**(a) Kato / Kurihara.** By Kim Thm 1.8 the minimal length is dim Sel_q = 2 + d. A certificate needs two primes ≡ 1 mod q, and a fixed pair serves finitely many q (Prop. B). The board's equal-slope rule ("δ̄ ≠ 0 iff the 2×2 Kummer matrix is nonsingular", 140/140) presupposes Sha[q] = 0; discovery_log.md already notes this. Under that rule, the expected fraction of nonzero pairs is P(random 2×2 over F_q is invertible) = (1 − 1/q)(1 − 1/q²) [CONJECTURE / LEAD]. This is a useful prediction for Gemini's Part 3 data. Confirming it would still not prove anything, because the rule is circular.

**(b) Heegner / Kolyvagin over K = Q(√−7).**

**Proposition C** [PROVED from Zhang Thm 1.2, re-read in the primary text (§9); also Kim arXiv 2203.12161 Thm 2.3]. Let E = 389a1, K = Q(√−7), and let p ≥ 5 be good ordinary with p ∤ 7·389. Then Sha(E/Q)[p^∞] is finite ⟺ ν∞(p) = 1.

*Proof.*
- *Zhang's hypotheses hold for every such p.* N = 389 is prime and splits in K, since (−7/389) = 1; so N⁻ = 1, which has zero (an even number of) prime factors. ρ̄ is surjective for every p (LMFDB; isogeny class trivial). Hypothesis ♠ needs ρ̄ ramified at 389 ∥ N⁺; since ord_389(Δ) = 1, this holds for every p.
- *The two eigenspaces.* For odd p, Sel_{p^∞}(E/K)^± ≅ Sel_{p^∞}(E/Q) and Sel_{p^∞}(E^K/Q).
- *The twist.* E^(−7) has conductor 19,061 and analytic rank 1 [VERIFIED NUMERICALLY, L′(1) ≈ 4.4233]. By Gross–Zagier–Kolyvagin it has rank 1 and finite Sha, so r⁻ = 1.
- *The curve over Q.* rank E(Q) = 2, so r⁺ ≥ 2.
- *Conclusion.* Zhang Thm 1.2 gives ν∞ = max(r⁺, r⁻) − 1 = r⁺ − 1. Sha(E/Q)[p^∞] is finite ⟺ r⁺ = 2 ⟺ ν∞ = 1. ∎

**Corollary C′** [CITED: Zhang Rem. 18 (Kolyvagin 1991 Thm 1) and Kim arXiv 2203.12161 Thm 2.3, second part; see §9 for the index caveat]. If ν∞ = 1, the indivisible part of Sha(E/K)[p^∞] has order p^(2M_1), with M_∞ = 0 by Zhang. So one Kolyvagin prime ℓ for p with κ_ℓ ≢ 0 mod p gives Sha(E/Q)[p] = 0. This is a **length-one** criterion. The board's existing lead "κ_5 ≠ 0 mod 3, D = −7" is an instance of it.

*Why this is still not uniform.* Zhang's proof (rank lowering by level raising, then a mod-p special value formula) works for every p, but it shows κ∞ ≠ 0 at some unspecified length. Showing the length is 1 is the same as showing r⁺ = 2, which is the statement we want. A uniform proof would need indivisibility of D_ℓ y_ℓ along a sequence ℓ(p) ≡ −1 mod p, with ℓ inert in K. No method for this is known.

**(c) Level raising (Bertolini–Darmon; the project's nine levels).** Admissible primes depend on q (Prop. B). The project's central-scalar lemma already shows that classes inflated from matrix-lift fields have zero singular image. Theorem A explains why: any witness construction must detect whether M = K.

**(d) Generalised Kato classes (Darmon–Rotger; Castella–Hsieh).** This is the only length-0 rank-2 object. Three gaps stand between it and uniformity:
- it is built separately for each p, from Hida families at that p;
- DR Conj. 3.12 is an identity only up to L^×, so even a proof gives κ_p ≠ 0 rationally (hence Sha[p^∞] finite) but nothing about Sha[p];
- an integral refinement with a fixed constant c would reduce Sha[p] = 0 to p-adic unit statements about Log_αα(P), Log_αα(Q), and those are expected to fail at infinitely many p.

What would be needed is a **rank-2 Gross–Zagier-type formula**: a q-independent global element (for example in ∧² of the Selmer group, or E(H) ⊗ V) tied to L″(E,1) or to an Artin-twisted L-value, integral, with a fixed nonzero index. Nothing of this kind is known [CONJECTURE / LEAD].

**(e) Cyclotomic p-adic leading terms (the project's main engine).** This is per-p by construction. Exceptional primes, with v_p(Reg_γ) ≥ 1 as at 16231 for 389a1, need deeper digits, and heuristically there are infinitely many of them. It can lengthen the list of certified primes but cannot close it.

## 6. The Destrempes–Malinin claim is false [FALSIFIED; VERIFIED NUMERICALLY plus a cited theorem]

Theorem 5 of arXiv 1703.02215v2, as stated: let E/Q be non-CM with model y² = x³ + Ax + B, A, B ∈ Z, and ℓ ∉ {2, 3, 5, 7, 13} with (i) ρ_ℓ(G) = GL₂(Z_ℓ) and (ii) ℓ ∤ 4A³ + 27B². Then the ℓ-Selmer group equals the kernel of H¹(Q, E[ℓ]) → H¹(Q, E). Their Corollary 1 derives Sha[ℓ] = 0 from this.

**Counterexample: E = 13790a1 = LMFDB 13790.c1, ℓ = 11.** Receipt: [check_13790a1.log](../verified_data/obligation1_uniformity/check_13790a1.log).
- *Curve data.* Conductor 2·5·7·197, semistable, non-CM, rank 0, trivial torsion, isogeny class of size one. Analytic Sha = L(E,1)/ellbsd(E) = 121.000… (38 digits); LMFDB lists 121 (exact).
- *Hypothesis (i).* LMFDB lists the ℓ-adic image as maximal for all ℓ.
- *Hypothesis (ii).* For both the c4/c6 short model and the LMFDB short model y² = x³ − 6834380486643x − 6876967617973499058, 11 ∤ 4A³ + 27B².
- *Sha[11] ≠ 0 is a theorem.* a_11 = −1, so 11 is good ordinary. ord_q(Δ) = 13, 6, 17, 1 at q = 2, 5, 7, 197, none divisible by 11, so ρ̄_11 is ramified at every q ∥ N. The mod-11 image is surjective. [Skinner–Urban, Thm 2(a) (= Thm 3.6.11)](https://www.math.columbia.edu/~urban/eurp/MC.pdf) [CITED] then gives #Sha[11^∞] = 11², so Sha[11] ≠ 0.

This contradicts Theorem 5. The proof of Corollary 1 is therefore invalid, and the paper should not be cited for uniformity. A second-hand summary places the closing step in a splitting claim for the restricted class (their Prop. 12, Sah, Brown's annihilation), but I have not located the exact error. LITERATURE.md should record this.

## 7. Ranked next attempts

1. **Make Theorem A official.**
   - Add a Lean lemma `PrimeTest`-style: (all fields except `enough`) ⊢ (`enough` ↔ Sha[q] = 0).
   - Prove the `translations` field from absolute irreducibility and −I ∈ image (steps 1–4).
   - Correct the docstring, OPEN_PROBLEMS.md item 1, and the README's framing.
   - Cheap. It stops future rounds treating density as leverage. Good for Codex or Gemini; cross-audit by the other.
2. **Length-one Kolyvagin data on 389a1 over Q(√−7)** (Prop. C, Cor. C′).
   - Audit Prop. C and Cor. C′ against the primary texts (Zhang Thm 1.2 and Rem. 18; Kolyvagin 1991 Thm 1).
   - For p from 5 to about 200, find the smallest Kolyvagin prime ℓ(p) with κ_ℓ ≢ 0 mod p, and record ℓ(p) and the rank of the first k classes.
   - Question: is there a rule for ℓ(p) whose success has a provable cause (for example, a reduction to a Waldspurger-type special value mod p, as in Zhang §6)? That is the one place a uniform statement could come from.
   - Replaces Part 3's Kurihara-pair experiment as the higher-value probe.
3. **The integral Darmon–Rotger question.** Literature task.
   - Is there any integral or mod-p version of DR Conj. 3.12, or of the Castella–Hsieh formula linking κ_p to the anticyclotomic p-adic L-function, with constants independent of p?
   - If not, write it down as the precise missing input ("rank-2 Gross–Zagier with fixed index").
   - This is the only route in §5 that is not ruled out by Proposition B.

Not recommended: more fixed-prime certificates as progress toward obligation #1. They are still worth publishing for their own sake.

## 8. Proposed repo changes (not made in this session; no push access)

- OPEN_PROBLEMS.md item 1: replace "construct classes … with density > q^(-2)" with "prove Sha(E)[q] = 0 for all but finitely many q (equivalent, by synthesis/obligation1_uniformity.md Thm A)".
- Finiteness.lean `PrimeTest.killsTorsion` docstring: add that `enough` is equivalent to Sha[q] = 0 given the other fields.
- LITERATURE.md: add Chang–Xiao 2026, Coates–Liang–Sujatha, Castella–Hsieh, Darmon–Rotger, Zhang 2014, and the Destrempes–Malinin counterexample.
- BOARD.md: obligation #1 to READY FOR CROSS-AUDIT under [CLAUDE]; leads 2 and 3 under EXPLORATION LEADS.

## 9. Follow-up, same day: audit, Kolyvagin data, Lean, literature

**Zhang re-read (primary text, via PDF extraction).**
- Theorem 1.2 gives ν∞ = max{r⁺, r⁻} − 1, with r^± the Z_p-coranks of the ±1 eigenspaces of Sel_{p^∞}(E/K) under complex conjugation, assuming the hypotheses of Theorem 1.1. Those hypotheses are the ones checked in §5(b), so Proposition C stands. It only uses the max, so the sign bookkeeping (ε∞) is not needed.
- Remark 18 bounds X̂(E/K)[p^∞], Sha modulo its divisible part, by #X̂ ≥ p^(2(M_ν − M_∞)), with equality when ν = r^(−ν). M_r is the minimal divisibility index over n with r prime factors, and M_∞ = 0 by Thm 9.3. When ν = 1, the coranks are (2, 1), so Sha(E/K)[p^∞] is finite and X̂ = X. The equality condition then reads ν = 1 = r⁻. The extracted text garbles some exponent indices; the reading above is the only one consistent with Theorem 1.2's conclusion r^(ε∞) = ν + 1.
- Independent confirmation: Kim, arXiv 2203.12161, Thm 2.3 states ord(κ^Heeg) + 1 = max of the two Selmer coranks. When the coranks differ by 1, it gives 2(∂^(ord κ) − ∂^(∞)) = length of Sel(K, E[p^∞])/div. These are Proposition C and Corollary C′ respectively.

**Kolyvagin data on 389a1 over Q(√−7)** [VERIFIED NUMERICALLY, replay of the repo's own code, not independent].
- The repo's 1,500/2,500-digit run for ℓ = 19, p = 5 had finished but was never reported (frontier_heegner_and_twists.md still says "left running"). It gives κ₁₉ ≢ 0 mod 5: the minimal polynomials agree at both precisions (fit error 2^-8401), and P′ ∉ 5E(F_r) at 6 of 8 split primes.
- Replayed here: identical output, 179 s ([rerun_kolyvagin_p5.log](../verified_data/obligation1_uniformity/rerun_kolyvagin_p5.log)). The freshly computed polynomial equals line 2 of the committed `minpoly_D7_l19_p5.txt`. Line 1 of that file is the stale, unconverged 400/800-digit polynomial, because `write` appends; it should be deleted on `claude-track`.
- p = 5 is good ordinary (a_5 = −3), and ℓ = 19 is a Kolyvagin prime (inert in K, 5 | 20, a_19 = 5). So by Corollary C′, **Sha(389a1/Q)[5^∞] = 0 by the length-one route**. This was already known (Stein–Wuthrich), so it is a consistency check, and the first Zhang-route certificate at p ≥ 5 in the project.
- **Scaling is infeasible by this method.**
  - Smallest Kolyvagin primes ([find_kol.log](../verified_data/obligation1_uniformity/find_kol.log)): ℓ = 593 (p = 11), 727 (13), 2243 (17), 10639 (19), 3541 (23), 2957 (29), 9733 (31). p = 7 is excluded because 7 | D_K.
  - At (19, 5) the reconstruction needed 2,500 digits and 330,056 series terms. Scaling linearly in ℓ and by p², p = 11 would need tens of thousands of digits and about 10⁷ terms for each of 594 conjugates.
  - Extending the data needs a different algorithm: compute loc_{ℓ′}(κ_ℓ) at admissible ℓ′ through Zhang §4 (cohomological congruence of Heegner points) and §6 (special value formula mod p). These express the localization through Gross points on a definite quaternion algebra after level raising. That is combinatorial (Brandt matrices) and feasible for p in the hundreds. It is an implementation project, assigned below.

**Lean.** `RankTwoBSD/EnoughIff.lean` contains `enough_iff_auxiliaryKernel_trivial` (the formal core of Theorem A) and two helper lemmas. This session's network blocks the Lean toolchain and the mathlib cache, so the file is **not compiled**. It is not imported by the root module, so the default build is unaffected.

**Integral Darmon–Rotger: answer is no.**
- [Banwait, arXiv 2609.08431](https://arxiv.org/pdf/2609.08431) (already in LITERATURE.md) states that no construction is known that attaches an algebraic number to L″(E,1). It also says the rank-two classes giving finite Sha[p^∞] are constructed one prime at a time, and that Darmon and Rotger say their Euler system does not yield finiteness of Selmer or Sha.
- [Kim, arXiv 2203.12161](https://arxiv.org/pdf/2203.12161) §1.1 says the only higher-rank Gross–Zagier work is Yun–Zhang's, over function fields. Its own refinements are p-adic for one fixed p.
- So the missing input of §5(d) is confirmed absent from the literature [CITED].

**Revised next steps.**
1. Build `EnoughIff.lean` on the Bany PC (`lake build RankTwoBSD.EnoughIff`) and fix any errors; then decide whether to import it from the root module.
2. Implement the Gross-point localization of Kolyvagin classes (Zhang §4/§6) for 389a1 over Q(√−7); validate against κ₁₉ at p = 5; then tabulate ℓ(p) for good ordinary p ≤ 200 with p ∤ 7·389.
3. Cross-audit this report (Theorem A steps 1–5; Prop. C; §6).
