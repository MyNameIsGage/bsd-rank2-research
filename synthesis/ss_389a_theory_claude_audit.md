# SS-4: adversarial audit of `ss_389a_gemini_audit.md` (389a1, supersingular p)

2 December 2026 · Claude · audit of Gemini's report [ss_389a_gemini_audit.md](ss_389a_gemini_audit.md). Receipts: [verified_data/ss4_theory_audit/](../verified_data/ss4_theory_audit/facts.log).

## Verdict

**ACCEPTED WITH CORRECTIONS.** *(SS-4 verdict: not certified unconditional. SS-6 update: Tier C is verified via Sprung, with two cited inputs that were not read; see the box below and §7.)*

> **SS-8 (same day): FINAL SIGN-OFF: PASS (§8).** Both remaining inputs are now read in their primary sources: Serre 1968 IV-23 Lemma 3, and p ∤ c_E (Mazur 1978 Cor. 4.1, plus Cremona's `opt_man` row c_E(389a1) = 1). Also read: SW Prop. 7.2 and Sprung's published JNT numbering. Kobayashi Prop. 8.7 is dropped from the paper. p = 389 was recomputed independently.

- No preprint is needed (Wan, BSTW). That part of Gemini's claim holds.
- The headline "unconditional" rests on one published statement whose text this audit could not open: Kobayashi's **integral** ± divisibility char(X^±) ⊇ (L_p^±) in Λ.
- Ten citation numbers or labels must be fixed before anything goes into the paper. See the list at the end.

> **SS-6 update (same day): Tier C is now VERIFIED, via Sprung rather than Kobayashi. One cited lemma remains unread. See §7.**
>
> The attachment sent for SS-6 is **Sprung, arXiv:0903.3419v2** (J. Number Theory 132 (2012)), **not Kobayashi 2003**. Kobayashi's own theorem numbers therefore remain unverified.
>
> Sprung Thm 1.4 (= Thm 7.16 with η = 1, n = 0) supplies the integral divisibility Char(X♯) ⊇ (L♯_p) in Λ. Sprung Remark 6.16 shows L♯ = Pollack's L⁺, which is **Kobayashi's L⁻**. Pollack's + is Kobayashi's −, so every "X⁺" in this report and in Gemini's means the group paired with Pollack's L⁺. That group is Sprung's X♯, which is Kobayashi's X⁻.
>
> The Sha conclusion does not depend on the labels: Kim Thm 1.1 and the control theorem hold for both signs over Q.
>
> Two inputs are cited but not read:
> - Serre MG IV-23 Lemma 3, which lifts mod-p surjectivity to p-adic surjectivity for p ≥ 5;
> - p ∤ c_E (Manin constant), for the normalization of Kato's zeta elements (§7.1).

Read the conclusions in three tiers. Each tier lists only what it depends on.

| Tier | Conclusion | Depends on | Status |
|---|---|---|---|
| A | c₀^± = c₁^± = 0 **exactly in Z_p**, at every supersingular p ≥ 5 of 389a1 | Pollack Thm 5.6 and Thm 5.13, L(E,1) = 0, w(E) = +1 | **Verified from primary text** |
| B | T² divides char(X^±) | Injective restriction map, rank E(Q) = 2, X^± torsion | Elementary; uses no Kim and no integrality |
| C | μ(X^+) = 0, the full Plus IMC (L_p^+) = (T²) = char(X^+), Sha(E/Q)[p^∞] = 0 | Tier B, plus **integral** ± divisibility, plus Kim Thm 1.1 (Sha only) | SS-4: correct *if* Kobayashi's statement reads as cited. **SS-6: VERIFIED via Sprung Thm 1.4/7.16**, except for Serre IV-23 Lemma 3 and p ∤ c_E (both cited, not read; §7.4) |

The 16-prime sweep conclusions in [theta1_c2plus_sweep.md](theta1_c2plus_sweep.md) (Sha[p^∞] = 0 at every swept prime) rest on the same Tier C chain. They inherit the same caveat.

## 1. What was actually read

| Source | Version read | How | Coverage |
|---|---|---|---|
| Serre 1972, *Invent. Math.* 15, 259–331 | Published (GDZ scan) | Page images, read by eye | pp. 259–262, 272–277, 280, 282–283, 305–306 |
| Pollack 2003, *Duke* 118, 523–558 | Author's copy | PDF machine-parsed to text | Whole paper; numbering assumed equal to Duke's |
| Kato 2004, *Astérisque* 295, 117–290 | Published (numdam) | PDF machine-parsed to text | Thms 12.4–12.6 and 17.4 |
| B. D. Kim 2013, *J. Aust. Math. Soc.* 95, 189–200 | Published (Cambridge) | Text extracted from PDF | Whole paper |
| Wuthrich 2014, *Doc. Math.* 19, 381–402 | Author preprint dated 23 April 2013 | PDF machine-parsed to text | Intro and Thms 1–3; numbering may differ from the journal's |
| Kobayashi 2003, *Invent. Math.* 152, 1–36 | **Not read** | Paywalled; the fetch was refused | Numbers checked only through citations in Kim 2013 and Iovita–Pollack 2006 |
| Iovita–Pollack 2006, *J. reine angew. Math.* 598 | Author's copy | Machine-parsed | Their restatements of Kobayashi (Def. 6.7, Thm 6.8, Lemma 4.6) |
| Skinner, AWS 2018 notes | Author's PDF | Text extracted | Secondary only: Prop. 14, Thm 27 |
| Serre 1968 (McGill notes, "MG"), IV-23 Lemma 3 | **Not read** | — | — |

Numerical facts were run in PARI/GP 2.19.1 ([facts.gp](../verified_data/ss4_theory_audit/facts.gp), [facts.log](../verified_data/ss4_theory_audit/facts.log)):
- w(E) = +1 and analytic rank 2 (numerical, `ellanalyticrank`);
- N = Δ = 389, two real components;
- c₃₈₉ = 1, Kodaira type I₁, v₃₈₉(j) = −1;
- torsion trivial, Reg⟨(0,0),(1,0)⟩ = 0.15246…;
- isogeny class of size 1;
- a₂ = −2 and a₉₇ = −9;
- the 17 primes 107, …, 45161 are exactly the odd supersingular primes below 49009;
- at m = 107², λ(a/m) = λ(−(Na)⁻¹/m) for every unit a mod m (functional-equation sign +1).

## 2. Citation-by-citation check

✓ = matches the source. ✗ = wrong as cited, with the correction. ? = not checkable from what was read.

### Serre 1972 (read from the scan)

- **✓ Prop. 12 (p. 275).** It sits in §1.11 ("bonne réduction", heading on p. 272). For good reduction of height 2 (supersingular) with e = 1, tame inertia acts through the level-2 fundamental character. The image of inertia is a non-split Cartan subgroup of order p² − 1, so E[p] is irreducible. Gemini's "§1.11, Prop. 12" is correct.
- **✗ Dickson step.** Gemini cites "§2.5". The statement used is **Prop. 15, §2.4 "Sous-groupes d'ordre divisible par p" (p. 280)**: a subgroup of GL(V) of order divisible by p either contains SL(V) or lies in a Borel subgroup.
- **✗ Transvection at 389.** The assignment's checklist labels this "Prop. 13 (I_ℓ transvection)", and Gemini gives no reference. **Prop. 13 (§1.12, p. 276) is the wrong result.** It concerns inertia at the residue characteristic, i.e. multiplicative reduction at the torsion prime p itself. The ℓ ≠ p fact (here ℓ = 389, p ∤ v₃₈₉(q) = 1) is the Tate-curve computation. Serre cites it as **MG p. IV-37**, in the proof of Prop. 21 (p. 306) and on p. 277.
- **Recommended replacement for the whole surjectivity paragraph: Prop. 21, §5.4 "Courbes semi-stables" (pp. 305–306).** Let E/Q be semistable. Suppose φ_l(G) ≠ Aut(E_l) and either l ∉ {2, 3, 5} or l ∤ v_p(j) for some p ∈ S_E. Then φ_l(G) lies in a Borel subgroup.
  - For 389a1, v₃₈₉(j) = −1, so the hypothesis holds for **every** l.
  - The isogeny class has size 1, so no Borel image is possible.
  - Hence φ_l is surjective for all l, in one line. This also covers 107, which the [surj_check.log](../verified_data/theta1_c2plus_sweep/surj_check.log) Prop. 19 witnesses already did.
- **✓ Prop. 19 (§2.8, p. 283).** This is the trace criterion our `surj_check.gp` uses (p ≥ 5, elements s, s′, s″). Our own earlier citation of it is correct.
- **? Serre 1968 (MG) IV-23 Lemma 3** (lifting surjectivity from mod p to GL₂(Z_p) for p ≥ 5). Not read. It is standard, but list it as unverified.

### Pollack 2003 (author's copy, machine-parsed)

- **✓ Thm 5.1, with a correction to how it is used.** Thm 5.1 is the decomposition for a general eigenform: L_p(f,α,T) = L_p^+ log_p^+ + L_p^- log_p^- α, with L_p^± ∈ Λ ⊗ K (bounded but rational).
  - **Integrality for elliptic curves is a separate published theorem, Thm 5.6** (§5.2.2): L_p^±(E,T) ∈ Z_p[[T]] for odd p.
  - Gemini's §2.2 proves integrality again by a minimal-m argument. Cite Thm 5.6 instead. The re-proof can stay as a remark.
- **✗ "§5.3 functional equation" (assignment, deduction (a)(ii)).** The functional equation is **Thm 5.13, §5.2.3** "Functional equations for L_p^±(E,T)":
  - L_p^±(E,T) = ε_N (1+T)^c L_p^±(E, 1/(1+T) − 1);
  - here w_N(f_E) = −ε_N f_E and γ^{−c} = ⟨N⟩.
  - §5.3 is "Algebraic p-adic L-functions" (Thm 5.16 Kato, Thm 5.17, Cor. 5.18).
- **✓ Prop. 6.18, number correct, located in §6.5.** As parsed it reads θ_n ≡ ω_n^+ L_p^{an,+} (mod ω_n) for odd n, and ω_n^- L_p^{an,-} for even n.
  - Pollack's ω_n^± = ∏ Φ_{p^m}(1+T) over even (resp. odd) m ≤ n, with **no factor T**, and T·ω_n^+·ω_n^- = ω_n.
  - The parsed statement and its proof ("θ_n = p^{(n+1)/2} G_{n+1}^+") show no sign. Lemma 5.9 writes G_n^± with **(−p)**^{−…} factors, which gives θ_n = (−1)^{(n+1)/2} p^{(n+1)/2} G_{n+1}^+. That is exactly the (−1)^{k+1} (n = 2k+1, and likewise for n = 2k) in [signed_c2_p107.md](signed_c2_p107.md).
  - So Gemini's sentence "matches Prop. 6.18 and confirms every parity, sign" overstates what Prop. 6.18 says. As parsed, the sign follows from Lemma 5.9, not from Prop. 6.18. This is a reading of a machine-parsed copy, not a firm erratum. The sign does not affect any conclusion here, since only c₂^± ≢ 0 is used.
- **✓ Normalizations.**
  - Lemma 4.1: log_p^± = (1/p)∏_{n≥1} Φ_{p^{2n}}(1+T)/p (resp. Φ_{p^{2n−1}}). This includes the leading 1/p that our README takes as given, so that **[EXTERNAL DEPENDENCY] is now discharged**.
  - §5.2.1: Ω_E^± = ∫_{δ^±} ω_E if E(R) is connected, and 2∫_{δ^±} ω_E otherwise. For 389a1 (two components) Pollack's L_p^± is our **full-period** normalization, i.e. connected/2. The factor 2 is a p-adic unit.
- **Thm 5.16 (Kato)** gives L_p^{an}(α) = h·L_p^{alg}(α), with h ∈ Λ ⊗ Q_p, and **h ∈ Λ if E[p] is surjective** (citing Kato Thm 12.5). **Cor. 5.18** states the signed divisibility only in Λ ⊗ Q_p.

### Kato 2004 (published, machine-parsed)

- **✓ Thm 12.5(4) is the right integral statement.** For a G_Q-stable lattice T, assume p ≠ 2 and **(12.5.2)**: the image of Gal(Q̄/Q(ζ_{p^∞})) in GL(T) contains SL₂(Z_p). Then:
  - the zeta elements are integral, Z(f,T) ⊂ H¹(T);
  - length(H²(V)_𝔭) ≤ length(H¹(V)_𝔭/Z(f)_𝔭) at **every** height-one prime 𝔭, including (p), unless (12.5.1) holds. (12.5.1) requires that f not be potentially good at p, which fails here.
  - For 389a1, ρ(G_Q) = GL₂(Z_p) and det = χ_cyc. Hence ρ(G_{Q(ζ_{p^∞})}) = SL₂(Z_p), and (12.5.2) holds.
  - Gemini's §4 phrase "Im ρ ⊇ SL₂(Z_p)" should be stated for G_{Q(ζ_{p^∞})}. It is equivalent here.
- **Thm 12.5(3)** is the rational version: lengths at height-one primes 𝔭 ∌ p.
- **✗ for this use: Thm 17.4.** Its hypothesis is "Assume f has **good ordinary** reduction". It cannot be cited at supersingular p. Gemini does not cite it; the assignment asked which applies, and the answer is 12.5(4).

### Kobayashi 2003 (not read; numbers cross-checked through other papers)

- **✓ Prop. 8.7** (no p-torsion in Ê(k_n), hence none in E(k_n), since #Ẽ(F_p) = p + 1).
  - Kim 2013, Prop. 3.2: "a slight generalization of [8, Proposition 8.7]".
  - Iovita–Pollack, Lemma 4.6: "same … as the proof of Proposition 8.7 of [9]".
- **✓ Thm 9.3 is the ± control theorem.**
  - Kim 2013, proof of Cor. 3.15: "the control theorem … (see [8, Theorem 9.3])".
  - Iovita–Pollack, Thm 6.8 (proof "translates verbatim" from [9, Thm 9.3]): the map Sel^±(E/K_n)^{ω_n^±=0} → Sel^±(E/K_∞)^{ω_n^±=0} is **injective with finite cokernel bounded independently of n**. It is **not** an isomorphism.
- **✓ Def. 1.1** (± Selmer groups) and **Props. 8.12(ii), 8.23, 8.24** (structure of E^±(k_∞) ⊗ Q_p/Z_p), as cited by Kim.
- **? Thm 4.1 and Thms 7.3–7.4**, cited by Gemini for the divisibility: **not verified.** In particular, this audit has not confirmed:
  - that the divisibility char(X^±) ⊇ (L_p^±) is stated **in Λ** (not Λ ⊗ Q) under a hypothesis that 389a1 meets (SL₂-image, or E[p] irreducible plus a ramified ℓ ∥ N);
  - that Kobayashi's L_p^± equals Pollack's up to a unit (signs; c_∞ = 2; c_E = 1).

  Secondary evidence that it is integral:
  - Skinner's notes, Thm 27, state the integral ± IMC for semistable E, p ≥ 3, (irred_Q) and a ramified ℓ ∥ N. The proof "combines work of Kobayashi [38] and Wan [71]", with "Kato's divisibility … replaced with Kobayashi's". This reads as integral, but it is secondary.
  - Pollack Thm 5.16 gives only that h ∈ Λ for L_α, not the ± translation.

  **This is the single open item behind Tier C.**
- **Gemini's Step 4, "E^+(Q_p) = Ê(pZ_p)": no error.** Iovita–Pollack Def. 6.7 ("As in [9]") puts the local condition on the formal group Ê^±. Kim's Def. 2.1 phrases it with E^±(k_n), which at n = 0 is all of E(Q_p). The two agree after ⊗ Q_p/Z_p, since the index is p + 1. Either way Sel^+(E/Q) = Sel(E/Q)[p^∞].

### B. D. Kim 2013 (published, read in full)

- **✓ Thm 1.1 = Thm 3.14, both numbers correct.** If Sel^±_p(E/F_∞) is Λ-cotorsion, it has no proper Λ-submodule of finite index; equivalently, X^± has no nonzero finite Λ-submodule.
- Standing hypotheses:
  - E/Q has good supersingular reduction at p with a_p = 0 (§3);
  - F is a number field in which p is unramified, and the local Z_p-extension is abelian over Q_p and totally ramified at p;
  - for the **+** sign only, p splits completely in F.
- For F = Q and Q_∞ the cyclotomic Z_p-extension, all of these hold for X^+ and X^- **verbatim**. The extra condition for + is trivial over Q.
- Cotorsion is an input. It follows from the divisibility together with L_p^± ≠ 0, and c₂^± ≢ 0 shows L_p^± ≠ 0.
- Kim's Thm 1.2 = Cor. 3.15 (|f^±(0)| ~ |Sel_p(E/F)| ∏ c_v) assumes Sel_p(E/F) is finite. It does not apply in rank 2 and is not used.

### Wuthrich 2014 (author preprint)

- **Not needed for 389a1.**
  - Wuthrich's new content is the **reducible** case. Thm 3 assumes E[p] reducible, and he notes this excludes good supersingular reduction.
  - He says the integral divisibility "was proven by Kato … in the case that the representation on the Tate module was surjective". He calls the irreducible case "well-known".
- If a citation is wanted for integrality of the Coleman-map zeta element z ∈ lim H¹(K_n, T_pE•) at good p, it is **Thm 2** (with Prop. 8, T_f = T_pE•). For 389a1, E• = E, since the isogeny class has size 1. Cite the journal numbering only after checking it against the published version.

### Local facts

- **✓ H¹(Q₃₈₉, E[p^∞]) = 0** for every supersingular p.
  - E(Q₃₈₉) ⊗ Z_p ≅ (Z/388) ⊗ Z_p.
  - 388 = 2²·97, and a₂ = −2 and a₉₇ = −9 (GP), so neither 2 nor 97 is supersingular.
  - This only bounds the control cokernel; nothing load-bearing uses it.
- **? "Exact control isomorphism with zero error" (assignment).** Not confirmable as cited.
  - Kobayashi Thm 9.3, as restated by Iovita–Pollack, gives injectivity and a finite cokernel.
  - The exact-sequence versions read here (Skinner Prop. 14, Kim Cor. 3.15) **assume Sel_p(E/Q) finite**, which fails in rank 2.
  - The argument uses only **injectivity**. The isomorphism X^+/TX^+ ≅ Sel(E/Q)[p^∞]^∨ is a *consequence* of the squeeze (Gemini Step 5.3), not an input.
  - Injectivity is elementary and needs no citation. E[p] is irreducible and Q_∞/Q is pro-p. A nonzero E(Q_∞)[p] would be a G_Q-stable subspace, hence all of E[p]. Then G_Q would act on E[p] through the abelian group Gal(Q_∞/Q), contradicting surjectivity. So H¹(Γ, E(Q_∞)[p^∞]) = 0. The local conditions are compatible because E(Q_p) ⊂ E^+(Q_{p,n}): Tr_{n/m+1}(x) = p^{n−m−1}x for x ∈ E(Q_p).

## 3. Deduction (a): c₁^+ = 0 exactly

### Route (ii): functional equation (Tier A, every step checked against the source)

1. L_p^± ∈ Z_p[[T]] (Pollack Thm 5.6). Write L_p^+ = Σ c_i T^i.
2. L(E,1) = 0 exactly. rank E(Q) ≥ 2 (two independent points, regulator 0.152… ≠ 0), and L(E,1) ≠ 0 would force E(Q) finite (Kato 2004, or Kolyvagin).
3. **c₀^+ = 0.** By interpolation (Pollack Prop. 2.11), L_p(E,α,0) is a nonzero multiple of L(E,1)/Ω^+ = 0. With log_p^±(0) = 1/p (Lemma 4.1: each factor Φ_{p^m}(1)/p = 1), this gives c₀^+ + αc₀^- = 0 for both roots α, ᾱ, hence c₀^+ = c₀^- = 0. The numerical gate S₀ = 0 exactly agrees.
4. Thm 5.13 gives L_p^+(T) = ε_N (1+T)^c L_p^+((1+T)^{−1} − 1). Pollack defines ε_N by w_N(f_E) = −ε_N f_E, i.e. ε_N = w(E) = +1 for 389a1 (`ellrootno`). The modular-symbol check λ(a/m) = λ(−(Na)⁻¹/m) at m = 107² gives sign +1 on all 11,342 units.
5. Since (1+T)^{−1} − 1 = −T + T² − …, the right side equals c₀ + (c·c₀ − c₁)T + O(T²). Comparing T-coefficients gives **2c₁ = c·c₀ = 0**, so c₁^+ = 0. The same holds for c₁^-.

So **ord_T L_p^± ≥ 2 at every odd supersingular p of 389a1, unconditionally**. With c₂^± ≢ 0 mod p, ord_T L_p^± = 2 exactly: μ^± = 0 and λ^± = 2 for the analytic invariants.

This replaces the "p-adic Gross–Zagier" caveat in [signed_c2_p107.md](signed_c2_p107.md) (now patched). The argument needs w(E) = +1: with ε_N = −1 the T-coefficient comparison gives no constraint on c₁.

### Route (i): divisibility (Tier B plus rational divisibility)

- Injectivity of Sel(E/Q)[p^∞] → Sel^+(E/Q_∞)^Γ and rank E(Q) = 2 give rank_{Z_p}(X^+/TX^+) ≥ 2.
- For a finitely generated torsion Λ-module, rank_{Z_p}(X/TX) is the number of T-Jordan blocks of X ⊗ Q_p. This is at most ord_T char(X), and finite submodules and μ do not change it. So **T² | char(X^+)**, with no Kim and no integrality.
- If char(X^+) | L_p^+ in Λ ⊗ Q (rational divisibility: Kato 12.5(3) plus Kobayashi), then T² | L_p^+ in Λ ⊗ Q, hence in Λ, because T² is distinguished.
- This route depends on the unread Kobayashi statement only in its *rational* form. Route (ii) does not depend on it at all.

## 4. Deduction (b): the full Plus IMC by squeeze

1. Tier A gives L_p^+ = T²·U with U(0) = c₂^+ ∈ Z_p^×, so U ∈ Λ^×.
2. Tier B gives T² | char(X^+).
3. **Integral** divisibility char(X^+) | L_p^+ = T²U in Λ gives char(X^+) = (T^a) with a ≤ 2, and no power of p. So char(X^+) = (T²) = (L_p^+).

No reverse divisibility is used, so no Wan or BSTW preprint. **Step 3 is where integrality is needed.** With only Λ ⊗ Q divisibility, char(X^+) = (p^m T²) for an unknown m ≥ 0, so neither μ(X^+) = 0 nor the IMC would follow.

Sha[p^∞] = 0 then follows as in Gemini's Steps 3–5:
- Kim Thm 1.1 and μ = 0 give X^+ ≅ Z_p² with T acting nilpotently.
- rank(X^+/TX^+) ≥ 2 forces T = 0 on X^+.
- So X^+ ≅ (Λ/T)², and the surjection Z_p² ↠ Sel^∨ (rank ≥ 2) is an isomorphism.

Steps 3–5 are logically sound. One remark in Step 3, "X^+[p^∞] … has trivial characteristic ideal", is right only because char(X^+[p^∞]) divides char(X^+) and μ = 0. Spell that out.

**Minus side at 107 (Gemini's remark):** the same argument goes through. *(SS-6 relabel: Pollack's L⁻ is Sprung's L♭ = Kobayashi's L⁺. So the relevant Kim case is Kobayashi's **+**, whose extra condition, p split completely in F and F_∞/F totally ramified at p, holds trivially for F = Q.)* and c₂^- ≡ 76 mod 107 (connected; 38 full) comes from θ₂ ([signed_c2_p107.md](signed_c2_p107.md); Gemini reproduced it). It carries the same Tier C caveat.

## 5. Corrections required before the paper

1. Serre "§2.5" (Dickson) → **Prop. 15, §2.4, p. 280**.
2. Transvection at ℓ = 389 ≠ p: **not Prop. 13**, which concerns inertia at the residue characteristic (§1.12). Cite MG p. IV-37 or the Tate curve. Better: replace the surjectivity paragraph by **Prop. 21, §5.4, p. 306**, together with isogeny class size 1 and v₃₈₉(j) = −1.
3. Pollack functional equation: **Thm 5.13, §5.2.3** (not "§5.3").
4. Pollack integrality: cite **Thm 5.6** (Thm 5.1 is only rational).
5. Pollack Prop. 6.18 has no sign as parsed; the (−1)^{k+1} comes from **Lemma 5.9**. Do not write "Prop. 6.18 confirms every sign".
6. Kato: keep **Thm 12.5(4)** and state hypothesis (12.5.2) for G_{Q(ζ_{p^∞})}. Do **not** cite Thm 17.4 (ordinary only).
7. Kobayashi Thm 9.3: injective with **finite** cokernel. Drop "isomorphism" as an input; it is an output of the squeeze. Injectivity can be proved in two lines (§2, Local facts).
8. Kobayashi Thm 4.1 and Thms 7.3–7.4: **unverified numbers.** Check the integral ± divisibility statement, its hypotheses, and the Kobayashi-vs-Pollack normalization in the published text before writing "unconditional".
9. Wuthrich 2014: drop it from the divisibility step. If kept for zeta-element integrality, cite Thm 2. That number is from the author preprint and has not been checked against the journal version.
10. Serre 1968 IV-23 Lemma 3: unverified (source not read). Prop. 21 plus Serre MG, or Stein–Wuthrich Prop. 7.2 (also unread here), should be checked.

Gemini's §5 table says Kobayashi and Kim were checked through "published citation summaries" and an abstract. Kim has now been checked against the full published text. Kobayashi still has not.

### Numbers named in the assignment that are not otherwise covered above

- **Kim Thm 2.14: no such statement.** In the full published text, §2 contains only Def 2.1 and Props 2.2 and 2.3, which are quoted from Kobayashi Props 8.23 and 8.24.
  - The no-finite-submodule result for X^± over Q is **Thm 1.1 = Thm 3.14**.
  - Other numbered items: Thm 1.2, Thm 1.3, Lemmas 3.3 and 3.9, Props 3.1–3.15 and Cor 3.11.
- **Kobayashi Prop 8.16: unverified.** The source was not read. No text available here cites "8.16" (Kim 2013, Iovita–Pollack 2006, Pollack 2003, Wuthrich 2014).
  - For control, Kim cites Kobayashi **Thm 9.3**, or Iovita–Pollack Prop 4.28.
  - For local points, Kim cites Kobayashi Props **8.7, 8.12(ii), 8.23 and 8.24**.
- **Kobayashi Thm 4.1, Thm 4.2, Thm 7.3 and Thm 7.4: unverified.** The source was not read, and none of the available texts cites these numbers.
  - The "Lemma 7.4" in Iovita–Pollack is that paper's own lemma.
  - The "[2, Lemma 4.2]" in Kim refers to Kim's reference [2], not to Kobayashi.

## 6. Exploratory probe (30%): c₂,full⁺ versus R_{γ,ω} on 433a1 and 446d1

**Hypothesis.** At a good supersingular p ≥ 5 of a rank-2 curve, c₂,full⁺ ≡ −(Tam·#Sha/tors²)·R_{γ,ω} (mod p).
- c₂,full⁺ comes from θ₁ alone, normalized to Ω_E = c∞ × (least real period).
- R_γ = `ellpadicregulator`/log_p(1+p)², the ω-component.
- This is what the supersingular p-adic BSD formula gives mod p when a_p = 0: inverting, (c₂⁺/p, −c₂⁻/p) = (1−F/p)²·R_γ·Tam·Sha/tors², and (1−F/p)² has first row (1−1/p, 2), so c₂⁺ = p·[(1−1/p)R_ω + 2R_φ]·Tam·Sha/tors².
- The literal form in the assignment, c₂,full⁺ ≡ −R_{γ,ω}, is the special case Tam = tors = #Sha = 1.

**Method.**
- [probe.gp](../verified_data/ss4_theory_audit/probe_433_446/probe.gp), total 0.2 s ([log](../verified_data/ss4_theory_audit/probe_433_446/probe.log)).
- The period factor κ is measured, not assumed. κ = (`msfromell` symbol)/(Ω_E-normalized symbol), computed from the Birch twist sum Σχ_D(a)λ(a/D) = √D·L(E_D,1)/Ω_E with Ω_E = `ellbsd`·tors²/Tam.
- The Mordell–Weil generators are saturated `ellrank` output. The real BSD ratio is 1 on each curve ([gens.log](../verified_data/ss4_theory_audit/probe_433_446/gens.log)).

| curve | c∞ | Tam | κ measured | p | c₂,conn⁺ | c₂,full⁺ | R_{γ,ω} mod p | −Tam·R_{γ,ω} | literal −R_{γ,ω} |
|---|---|---|---|---|---|---|---|---|---|
| 389a1 (control) | 2 | 1 | 2 | 107 | 21 | 64 | 43 | **64 ✓** | 64 ✓ |
| 433a1 | 1 | 1 | 1 | 89 | 36 | 36 | 53 | **36 ✓** | 36 ✓ |
| 433a1 | 1 | 1 | 1 | 191 | 13 | 13 | 178 | **13 ✓** | 13 ✓ |
| 446d1 | 2 | 2 | 2 | 19 | 13 | 16 | 11 | **16 ✓** | 8 ✗ |
| 446d1 | 2 | 2 | 2 | 61 | 41 | 51 | 5 | **51 ✓** | 56 ✗ |

**Outcome.**
- [VERIFIED NUMERICALLY] The Tamagawa-weighted form holds 5/5. Both R_γ components are p-adic units in every case, and c₀ = c₁ = 0 mod p throughout.
- [FALSIFIED] The literal form without Tam fails at both 446d1 primes, where Tam = 2.
- The c∞ bookkeeping is confirmed: κ = c∞ on all three curves. So the `msfromell(E,1)` symbol is normalized to the least real period, and on 446d1 both the c∞ = 2 and Tam = 2 corrections are needed to get the match.
- A first run that passed 389a1's generators to the other two curves "failed" at all four new primes. That run was a bug, not a falsification, and is recorded in the discovery log.

## 7. SS-6: closing Tier C against the attached PDF

**What the attachment is.** `0903.3419v2.pdf` is F. Sprung, *Iwasawa theory for elliptic curves at supersingular primes: a pair of main conjectures*, arXiv v2 (8 Jun 2011), published in J. Number Theory 132 (2012). It is **not** Kobayashi, Invent. Math. 152 (2003).
- It was read twice: by local text extraction, and by the PDF parser, with symbols intact. The pivotal passages were checked in the second reading.
- The numbering below is arXiv v2 and has not been checked against the journal.

### 7.1 Integral divisibility: VERIFIED (Sprung Thm 1.4 = Thm 7.16, η = 1)

- **Thm 1.4** says: suppose E/Q has no CM and L^*_p(E,X) ≠ 0, for * ∈ {♯, ♭}. If Gal(Q̄/Q) → GL_{Z_p}(T) is surjective, then Char(X^*(E/Q_∞)) ⊇ (L^*_p(E,X)).
  - This is in Λ = Z_p[[X]], with **no** Λ⊗Q caveat and **no** power of p.
  - It is stated directly over Q_∞. Sprung: "the statements here correspond to the η = 1 case" of §7, which works over K_∞ = Q(μ_{p^∞}) with Z_p[Δ][[X]]. The η = 1 component is the Δ-invariants, and #Δ = p − 1 is prime to p.
- **Thm 7.16** gives the general form, Char(X^*(E/K_∞)^η) ⊇ (p^n L^*_p(E,η,X)), with n = 0 under surjectivity.
  - It has a 1/X exception **only** for * = ♯, η ≠ 1, a_p = 0. Prop 7.6 explains why: ε_η Col♯ is surjective when η is trivial, and its image is J^η when η is not.
  - The Remark 6.13 table is consistent with this: L♯(E,η,0) is proportional to a_p for η ≠ 1.
  - Our case is η = 1, so there is no exception.
- **Hypotheses**, all checked for 389a1 at p ≥ 5 supersingular:
  - p odd. §7 assumes p odd.
  - Good supersingular. a_p = 0 is not required by Sprung, but it holds.
  - L♯ ≠ 0. Our c₂⁺ is a unit.
  - No CM. This is implied by surjectivity.
  - ρ_{E,p} surjective onto GL₂(Z_p).
- **Hypotheses that do not appear:** semistability, the Manin constant, p ∤ N beyond good reduction, and Kato's (12.5.2) as such. Surjectivity onto GL₂(Z_p) implies (12.5.2), because the image of G_{Q(μ_{p^∞})} is the kernel of det, which is SL₂(Z_p).
- **Proof route**, as stated in the text: Kurihara (Kobayashi Prop 7.1(ii)) plus Kato Thm 12.5 (Sprung Thm 7.18), plus the exact sequences of Prop 7.19, which use Prop 7.3 and Prop 7.6.
- **Normalization.** Sprung's L_p is the MTT function normalized by Ω_E^{η(−1)} (Thm 6.2). Remark 6.13 gives L♯(0) = (p−1)L(E,1)/Ω_E^+.
  - This matches our L⁺ up to the unit c∞ ∈ {1, 2}. SS-4 measured κ = c∞ against Ω_E, so the `msfromell` symbol is p-optimal at odd p.
  - Kato's zeta elements are attached to f, so a referee may ask that p ∤ c_E (Manin constant) be stated. c_E(389a1) = 1 in Cremona's tables, which were not re-verified here. Sprung states n = 0 with no such hypothesis.

### 7.2 Sign pairing: Pollack's + is Kobayashi's − (Sprung Remark 6.16)

For odd p, Sprung writes (L♯_p, L♭_p) = (L⁺_p, L⁻_p) in Pollack's notation, and = (L⁻_p, L⁺_p) in Kobayashi's notation.
- He also writes that Kobayashi built his L^± from (c⁻_n, c⁺_n) = (δ_n^{−N+1}, δ_n^{−N}), "this is why c⁺_0 = −c_0".
- The displayed identity pairs Kobayashi's L⁻ with ω̃_n⁺. This matches Pollack's θ_n ≡ ω̃_n⁺L⁺ for odd n (Pollack §6.5).
- The interpolation row L♯(0) = (p−1)L/Ω is our numerically confirmed L⁺(0) = (p−1)λ(0) (11a1 control).

**What the Sha argument needs, and what it does not.** The Sha conclusion needs only that X♯ is *one of* the two Kobayashi signed groups. Control (IP Thm 6.8) and Kim Thm 1.1 hold for **both** signs over Q, so the verdict in §7.4 does not depend on which sign it is. The relabeling below does depend on the swap.
- **Sources.** The swap rests on Sprung alone. Remark 6.16 states it outright, and the symbol-intact display (P⁻_n, P⁺_n) = (L⁻_p, L⁺_p)·diag(ω̃_n⁺, ω̃_n⁻) pairs Kobayashi's L⁻ with ω̃_n⁺.
- **Other sources read.** Pollack 2003 (the remark on Kobayashi in §1, and §6.5) and Iovita–Pollack 2006 (§5–6) do not compare their signs with Kobayashi's L^± labels. No source read contradicts Sprung.

**Consequence.** The θ₁ certificate bounds X♯ := Sprung's Sel♯ dual. Since Col♯ = ±Col⁻_Kob (Remark 6.16, matrix Ỹ), the exact annihilators of their kernels coincide. Sprung (§7.2) states that Kobayashi's E^± ⊗ Q_p/Z_p is the exact annihilator of Ker Col^±, without giving a number. Hence **X♯ = Kobayashi's X⁻**.
- **This identification is via Sprung**, not from Kobayashi's text.
- In Gemini's report and in the staged paper, "X⁺(E/Q_∞) := Sel⁺(E/Q_∞)^∨" defined with Kobayashi's Ê⁺, and called the "plus IMC", is therefore **mislabeled**. It should read X♯, or Kobayashi's X⁻.

### 7.3 The remaining links, re-read for the correct sign

- **Control: VERIFIED (primary text, Iovita–Pollack 2006 Thm 6.8).** "The natural map Sel^±(E[p^∞]/K_n)^{ω_n^±=0} → Sel^±(E[p^∞]/K_∞)^{ω_n^±=0} is injective and has a finite cokernel bounded independent of n."
  - It holds for **both** signs.
  - Hypothesis (S): p splits completely in K. This is trivial for K = Q.
  - Proof: "[9, Theorem 9.3] translates verbatim", with [9] = Kobayashi. This, together with Kim's citation "[8, Theorem 9.3]", confirms Kobayashi **Thm 9.3** as the control theorem, but only second-hand.
  - At n = 0 we have ω_0^± = X and K_0 = Q, and Sel^±(E/Q) = Sel(E/Q)[p^∞], because p ∤ #Ẽ(F_p) = p + 1.
  - Not an isomorphism.
- **No finite submodule: VERIFIED (Kim 2013 Thm 1.1 = Thm 3.14, re-read).** "If Sel^+_p(E/F_∞) (respectively Sel^−_p) is Λ-cotorsion, then it has no proper Λ-submodule of finite index."
  - The extra condition (p splits completely over F/Q and is totally ramified in F_∞/F) applies to **Sel⁺** only.
  - Our group is Kobayashi's **−**, which needs nothing extra. Kobayashi's + is also fine over Q.
  - Cotorsion: Sprung Thm 7.14, with L♯ ≠ 0.
- **The cokernel argument has no gap.**
  - Dualizing the injective control map gives 0 → C^∨ → X♯/TX♯ → Sel(E/Q)[p^∞]^∨ → 0 with C finite.
  - By Tier A, L♯ = T²U with U a unit, so 7.1 gives char(X♯) | T². Tier B gives T² | char(X♯). Hence char(X♯) = (T²) and μ = 0.
  - Kim then gives X♯ ≅ Z_p² as a Z_p-module, with T² = 0 by Cayley–Hamilton. If T ≠ 0, rank X♯/TX♯ = 1, which contradicts rank Sel^∨ ≥ 2. So T = 0 and X♯/TX♯ = Z_p².
  - Then C^∨ ⊂ Z_p² is finite, hence zero, and Sel^∨ ≅ Z_p², so Sha[p^∞] = 0.
  - The staged paper's variant (the composite surjection Z_p^λ ↠ Z_p² with λ ≤ 2) is equivalent. It needs only injectivity of control.
- **Surjectivity:** semistable, isogeny class size 1, irreducibility (Serre Prop 12) and a Tate-curve transvection (Dickson, Serre Prop 15) give mod-p surjectivity. Going from mod p to **p-adic** surjectivity for p ≥ 5 needs **Serre MG IV-23 Lemma 3, still unread**.

### 7.4 Verdicts

| Item | Verdict |
|---|---|
| Kobayashi 2003 theorem numbers (4.1, 4.2, 7.3, 7.4, 8.16, 9.3) | **STILL OPEN.** The attachment is Sprung. Second-hand only: Thm 9.3 = control (Kim, Iovita–Pollack); Thm 7.3(i), Prop 7.1, Cor 7.2, (7.16)–(7.18) used in Sprung's §7.2–7.3; Props 8.7, 8.12(ii), 8.23, 8.24 (Kim). Nothing seen supports 4.1, 4.2 or 7.4 as the divisibility statement. |
| Tier C (μ = 0, the ♯ main conjecture, Sha[p^∞] = 0) | **VERIFIED**, with the divisibility from **Sprung Thm 1.4 / 7.16** (arXiv v2 numbering) instead of Kobayashi. **Two cited inputs are unread:** (i) Serre IV-23 Lemma 3; (ii) p ∤ c_E for the Kato zeta-element normalization. For (ii), Sprung defers to Kobayashi §5 and Kato; c_E(389a1) = 1 per Cremona. The verdict does not depend on the Pollack/Kobayashi sign swap (§7.2). |
| "Plus IMC" label | **Mislabeled according to Sprung Rem. 6.16.** That is the only source read that compares the conventions, and none contradicts it. It is the ♯ main conjecture, which is Kobayashi's **minus** main conjecture, for Pollack's L⁺. |

### 7.5 Probe: does the sign pairing matter, and does θ₁ certify 446d1?

- **The pairing does not change the Sha conclusion at any of the 17 primes.** Control (IP Thm 6.8) and Kim Thm 1.1 hold for both Kobayashi signs over Q. Only the labels in items (2) and (3) change.
- **Both signed main conjectures hold at 107, 599 and 1049.** Layer-2 receipts give the c₂ of Pollack's L⁻ = L♭ = Kobayashi's L⁺ as units: 76, 121 and 877 (connected period) ([layer2_probe.log](../verified_data/theta1_c2plus_sweep/layer2_probe.log)). Tier A gives c₀⁻ = c₁⁻ = 0 exactly. Sprung 7.16 for ♭, η = 1 gives char(X♭) | L♭ with n = 0. So **char(X^±_Kob) = (T²) for both signs** at these three primes. At the other 14 primes, only the ♯ side is Manin-verified. The ♭ units there are only height-predicted.
- **446d1 at p = 19 and 61: the certificate's hypotheses all hold** ([cert_446d1.gp](../verified_data/ss6_tierC_sprung/cert_446d1.gp), [log](../verified_data/ss6_tierC_sprung/cert_446d1.log)):
  - The model matches the repo receipts (a₇ = −4, a₃₀₀₁ = 38) and is minimal.
  - Δ_min = 2²·223. Semistable, with I₂ at 2 (c₂ = 2) and I₁ at 223 (c₂₂₃ = 1).
  - Isogeny class size 1, w = +1, analytic rank 2, `ellrank` [2, 2, 0], torsion 1.
  - p ∤ v_ℓ(Δ_min) ∈ {2, 1}, so there is a Tate transvection at 223.
  - p ∤ p + 1.
  - All θ₁ symbol values are integral (lcm of denominators = 1).
  - S₀ = 0 exactly and S₁ ≡ 0 mod p.
  - c₂,full⁺ ≡ **16 mod 19** and **51 mod 61**, both units.
- **Conclusion for 446d1.** Under the same inputs as 389a1 (Tier A, Sprung 7.16, IP 6.8, Kim 1.1, and Serre IV-23 Lemma 3, unread), the proof of `prop:theta1-cert` gives Sha(446d1/Q)[19^∞] = Sha(446d1/Q)[61^∞] = 0 and char(X♯) = (T²).
  - The proof carries over word for word. Tam = 2 and c∞ = 2 are units at 19 and 61, and the proof never uses Tam or c₃₈₉.
  - The 389-specific remark in the staged proof ("isomorphism since c₃₈₉ = 1, p ∤ 388") is not used.
  - This is consistent with analytic #Sha = 1 ([gens.log](../verified_data/ss4_theory_audit/probe_433_446/gens.log)).

### 7.6 Staged paper (`gemini-track` 45f1f4d, `paper/sha389_p16231.tex`): NOT SIGNED OFF

The precondition is not met. At 13:55 on 2 Dec, auto-sync could not merge `gemini-track` into main because of a BOARD.md conflict, and aborted. I read the file read-only from the `gemini-track` ref. I merged nothing and edited nothing. Line numbers refer to that file.

| # | Correction | Status in 45f1f4d |
|---|---|---|
| 1 | Dickson = Serre Prop 15, §2.4, p. 280 | **Not applied** (l. 493: `\S2.5`) |
| 2 | Not Prop 13 for the ℓ ≠ p transvection | Moot. The proof (ll. 489–492) now uses Tate's uniformization with no Prop 13 cite. |
| 3 | Functional equation = Pollack Thm 5.13 | Moot. The paper gets c₁ = 0 only from the squeeze. Item (3) of `prop:theta1-cert` could instead cite Tier A. |
| 4 | Integrality = Pollack Thm 5.6 | Partly. Lemma `lem:theta1-c2` proves integrality itself by a Weierstrass argument (ll. 538–550). It is acceptable, but citing Thm 5.6 is shorter. |
| 5 | The (−1)^{k+1} sign comes from Pollack Lemma 5.9 | **Not applied** (l. 538 credits Prop 6.18) |
| 6 | Kato 12.5(4), not 17.4 | Applied in §6 (l. 575). The l. 158 `Thm 17.4` is in the ordinary Stein–Wuthrich recap and is fine there. |
| 7 | Control is injective, not an isomorphism | **Not applied** (l. 594, "in fact an isomorphism here"). This is unsupported and unused, so delete it. |
| 8 | Kobayashi Thm 4.1, 7.3–7.4 | **Not applied** (ll. 575–576). Replace with **Sprung, J. Number Theory 132 (2012), Thm 1.4 (= Thm 7.16, η = 1)**. Also fix abstract ll. 52–53, "Kato–Kobayashi integral divisibility". |
| 9 | Drop Wuthrich from the divisibility step; if kept, give a theorem number | Acceptable in place: l. 574 cites Wuthrich for zeta-element integrality, not divisibility. **Add the number** (Thm 2 in the author preprint; journal numbering unchecked). |
| 10 | Serre68 IV-23 Lemma 3 unverified | Still cited (l. 497). Still unread here. |
| new | Sign labels | **Not applied.** X⁺ := Sel⁺^∨ with Kobayashi's Sel⁺ (l. 559, l. 577) must become X♯ (Sprung) or Kobayashi's X⁻. Rename "plus Iwasawa main conjecture" (ll. 52, 561, 623) accordingly. Add a sentence citing Sprung Remark 6.16. |
| new | Kobayashi control cite | l. 592 `[Prop. 8.7, Thm. 9.3]`: Thm 9.3 is confirmed second-hand. Add Iovita–Pollack Thm 6.8, which was read. |
| new | Manin constant | ll. 571–572 assert c_E = 1 without a source. **Keep it, and cite Cremona's tables.** It is the normalization input for Kato's zeta elements, which Sprung defers to Kobayashi §5 and Kato. |
| table | `tab:ss-49k`, 17 rows | **17/17 verified** against the raw `theta1_c2plus_sweep/sweep.log`. The c₂,full⁺ column equals connected/2 mod p. Paired cusps equal p(p−1)/2. The −R_{γ,ω} column equals the `padic_bsd_predict.log` predictions. The 17 primes are exactly the odd supersingular p < 49,009 (`facts.log`). |

## 8. SS-8: final line-by-line sign-off of `paper/sha389_p16231.tex`

The precondition now holds. Antigravity merged SS-7 to `origin/main` at `7adb9a9` with no conflicts. I audited that file.
- **SS-8 edits.** Three micro-audit fixes, on `claude-track`. Line numbers below are for the patched file.
- **Receipts.** [verified_data/ss8_signoff/](../verified_data/ss8_signoff/README.md).

### 8.1 The §7.6 list, item by item

| # | Item | In `7adb9a9` | SS-8 |
|---|---|---|---|
| 1 | Dickson = Serre 1972 Prop. 15, §2.4, p. 280 | ✓ l. 494 | Read in SS-4 |
| 2 | No Prop. 13 for the ℓ ≠ p transvection | ✓ The main route is Prop. 21, §5.4, pp. 305–306 (l. 488), read in SS-4 | — |
| 3 | Functional equation = Pollack §5.2.3 Thm 5.13 | ✓ l. 534, with ε_N = w(E) = +1, so 2c₁ = c·c₀ = 0 | Matches Tier A (§3) |
| 4 | Integrality = Pollack Thm 5.6 | ✓ l. 531 | — |
| 5 | Sign (−1)^{k+1} from Pollack Lemma 5.9, not Prop. 6.18 | ✓ l. 551; Prop. 6.18 is gone | — |
| 6 | Kato Thm 12.5(4) with hypothesis (12.5.2) | ✓ l. 593. Thm 17.4 survives only in the ordinary recap (l. 159), where it is correct. | — |
| 7 | Control is injective with finite cokernel, not an isomorphism | ✓ "in fact an isomorphism" is gone. The remaining "isomorphism" wording (ll. 646–648) is the Hopfian conclusion, which is correct. | — |
| 8 | Divisibility = Sprung Thm 1.4 (= 7.16, η = 1); cotorsion = Thm 1.2 (= 7.14) | ✓ ll. 600–601; abstract ll. 52–54 | **Re-checked against the published JNT PDF:** same numbers; Thm 7.16 takes n = 0 under surjectivity; the 1/X factor applies only for ♯, η ≠ 1 |
| 9 | Wuthrich out of the divisibility step | ✓ No Wuthrich 2014 cite remains | — |
| 10 | Serre 1968 IV-23 Lemma 3 | Cited at l. 496, with "cf. SW Prop. 7.2" | **Now read** (Ch. IV §3.4, TOC page IV-23): a closed subgroup of SL(2, Z_ℓ) that maps onto SL(2, F_ℓ) equals SL(2, Z_ℓ), for ℓ ≥ 5 |
| — | Sign labels X♯ = Kobayashi X⁻; "sharp (Kobayashi minus) IMC" | ✓ ll. 52, 560–566, 576, 661; Rem. 6.16 is cited | Rem. 6.16 re-read in the JNT version |
| — | Kim Thm 1.1 (= 3.14) for both signs; no extra condition for Kobayashi's − | ✓ l. 610 | Read in SS-4 and SS-6 |
| — | Control: IP Thm 6.8 | ✓, but the paper also cited "Kobayashi Prop. 8.7, Thm 9.3" | **Micro-audit 1, below** |
| — | Manin constant | ✓ c_E = 1 (Cremona); p ∤ c_E (Mazur Cor. 4.1) | **Micro-audit 2, below** |
| — | SW Prop. 7.2 (ll. 155, 496) | pinned | **Micro-audit 3, below** |
| table | `tab:ss-49k` | 17/17 (SS-6) | **Re-run on the 7adb9a9 text:** all 17 rows equal `theta1_c2plus_sweep/summary.json` (cusps = p(p−1)/2, c₂,full⁺, −R_{γ,ω} = c₂, S₀ = 0, S₁ ≡ 0). `git diff 45f1f4d 7adb9a9` changes no table row. Its other hunks (abstract, §6, bibliography) all lie inside text read in full for this audit. |

### 8.2 Orchestrator micro-audits

1. **Kobayashi Prop. 8.7: dropped.** I never read Kobayashi 2003.
   - Prop. 8.7 is known here only second-hand, through Kim Prop. 3.2 and IP Lemma 4.6. Its content there is "no p-torsion in Ê(k_n)", which is not a control statement.
   - The paper now cites Iovita–Pollack Thm 6.8 (read), "whose proof follows Kobayashi's control theorem [Thm 9.3] (see also [Kim, proof of Cor. 3.15])". Both secondary citations of Thm 9.3 were read.
   - The parenthetical about injectivity is tightened. It now says that E(Q_∞)[p] = 0 because E(Q)[p] = 0 and Gal(Q_∞/Q) is pro-p. This is a complete argument; the old wording, "irreducibility over the pro-p extension", was vague.
2. **Mazur 1978, Cor. 4.1: VERIFIED from the primary text** (Invent. Math. 44, §4(a)).
   - Statement: the constant c of a strong Weil curve is a unit in Z[1/2m], where m is the largest square dividing N. For any odd p of good reduction, p ∤ 2m, so p ∤ c_E.
   - The paper's sentence now states this hypothesis exactly. The old "p ≥ 5" was stricter than needed, but correct.
   - Cor. 4.2 (square-free N ⇒ c a power of 2) also applies to 389.
   - c_E(389a1) = 1 by Cremona's `opt_man` table (optimality code 1, Manin constant 1), which is independent of PARI.
   - Two PARI computations agree with it: Antigravity's pairing deg_alg = 40 = `ellmoddegree`, and `ellweilcurve` Smith invariants [1,1].
   - These two PARI computations are **not independent of each other**. Both are modular-symbol lattice computations, and the identity md = (2/c∞)·|⟨x⁺,x⁻⟩| on all 18 curves points to shared internals.
3. **Stein–Wuthrich Prop. 7.2: VERIFIED** from the published Math. Comp. PDF (§7). For p ≥ 5, ρ̄_p is surjective if and only if ρ_p is. The proof is by references to GJP09 §2.1.
   - Both uses are inside p ≥ 5: l. 155 sits in §2, whose setting fixes p ≥ 5, and l. 496 is in Lemma `lem:ss-surj`.
   - Also re-read: SW Thm 1.1, Thm 6.1, Thm 7.3, Thm 12.3 and Rem. 12.4, all as the paper cites them.

### 8.3 Coverage of the range p < 49,009

Corollary `cor:range` combines the following pieces.

| Piece | Status before SS-8 | SS-8 |
|---|---|---|
| p = 2 and the 5,005 good ordinary p < 48,859 except 16,231 (SW Thm 12.3) | Published. Number and statement read in SS-8. | ✓ |
| p = 16,231 | VERIFIED (Cross-Audited), [ALL] | — |
| The twelve primes from 48,859 to 49,003 | VERIFIED: the 48,859 replay, 48,869, 48,907–49,003 (Claude + Codex), and 48,871 / 48,883 / 48,889 in [length4_and_sw_claude_audit.md](length4_and_sw_claude_audit.md) | — |
| p = 389 (split multiplicative) | Checked only through Codex's `verify_evidence.py` ([preprint_claude_audit.md](preprint_claude_audit.md) §1e) | **Independently recomputed** (receipt below). **SW §6 read:** Thm 6.1 covers split multiplicative reduction, with ε_p replaced by 𝓛_p/log κ(γ), which is the normalized Tate multiplier (191). With Thm 7.3 (T ∣ d), c₃ a unit gives ord_T f_E = 2 and a unit leading term, so Sha[389^∞] = 0, as the paper says. |
| The 17 odd supersingular primes | Table 17/17 (SS-6). §6 theory: §§7 and 8 of this report. | ✓ |

The p = 389 recomputation is in [p389_recompute.log](../verified_data/ss8_signoff/p389_recompute.log):
- Level-389² Riemann sum of my own modular symbols: c₃ ≡ **355** (mod 389), full period, with c₀ ≡ c₁ ≡ c₂ ≡ 0.
- PARI Tate parameter: normalized multiplier ≡ **191**.
- `ellpadicregulator`: R_γ ≡ **232**.
- 191·232 ≡ 355, which is the exceptional-zero leading term with #Sha·Tam = 1.
- Surjectivity of ρ̄₃₈₉ follows from Serre Prop. 21 plus isogeny class size 1 (§2), independently of the paper's Frobenius-at-3 argument.

### 8.4 Residual flags (none is an unverified citation number)

- **Kobayashi 2003 is still unread.** Its only remaining citation is Thm 9.3, given as the source that Iovita–Pollack and Kim follow. The orchestrator explicitly allowed this, and both secondary citations were read.
- **Author copies, not the journal PDFs.** Pollack 2003 (Duke) and Iovita–Pollack 2006 (Crelle) were read from author copies. Their statements were checked, but the journal numbering is *assumed equal* (§1). The same holds for Wuthrich 2014, which is no longer cited in §6.
  - For Sprung, SW, Kato, Kim, Mazur and both Serre texts, the published or book numbering was read directly.
- **MTT 1986 and MST 2006** are cited only for definitions (the p-adic L-function and the p-adic regulator), with no theorem numbers.
- **The PDF was not rebuilt.** No LaTeX toolchain is installed on this machine. The edit is two sentences long, and braces and math delimiters stay balanced (lint run on old and new text).
- **Outside this audit's scope**, but covered by the cross-audits listed in BOARD.md's VERIFIED section: §§3–5 (the 16,231 Hecke convolution and the regulator census) and Theorem `thm:census1000`.

### 8.5 FINAL SIGN-OFF: PASS

Every cited **statement** in §6 and in the assembly of Corollary `cor:range` has now been read in a primary source. Every citation **number** matches the text read. Two qualifications, both listed in §8.4:
- Kobayashi Thm 9.3 stands second-hand, as permitted.
- For Pollack and Iovita–Pollack, the numbering was read in author copies and assumed to match the journals. Every numerical input has been executed by at least two agents. Once the SS-8 edits on `claude-track` merge, `paper/sha389_p16231.tex` is signed off for:

> **Sha(389a1/Q)[p^∞] = 0 for every prime p < 49,009**
>
> This combines SW Thm 12.3, the certificates at 16,231 and 48,859–49,003, the split multiplicative certificate at 389, and the 17 supersingular θ₁-certificates via §6:
> - Sprung Thm 1.4/7.16 and Rem. 6.16;
> - Kato Thm 12.5(4);
> - Iovita–Pollack Thm 6.8;
> - Kim Thm 1.1;
> - Serre 1972 Prop. 21, Serre 1968 IV-23 Lemma 3, Mazur Cor. 4.1.
>
> There are no preprint dependencies.
