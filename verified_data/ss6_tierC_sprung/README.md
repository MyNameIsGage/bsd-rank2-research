# SS-6 receipts

- **Source read:** `0903.3419v2.pdf` (sha256 `7abdab1d78ea1240cd44ba2eefaf1d54211f6518843159329b0527a419c57b3d`), which is F. Sprung, *Iwasawa theory for elliptic curves at supersingular primes: a pair of main conjectures*, arXiv v2 (8 Jun 2011), J. Number Theory 132 (2012). It is **not** Kobayashi 2003. It was read by local text extraction, and again with the arXiv PDF parsed with symbols intact.
- **Statements used** (arXiv v2 numbering):
  - Thm 1.4 (= Thm 7.16 with η = 1, n = 0 under surjectivity of Gal(Q̄/Q) → GL_{Z_p}(T));
  - Remark 6.13 (interpolation table) and Remark 6.16 (♯/♭ versus Pollack and Kobayashi signs);
  - Prop 7.6 (image of Col♯), Thm 7.14 (cotorsion), Thm 7.18 (Kato), Prop 7.19.
- **Also used** (read earlier, SS-4): Iovita–Pollack 2006 Thm 6.8 (control, both signs) and Kim 2013 Thm 1.1 = Thm 3.14.
- `cert_446d1.gp` / `.log`: every hypothesis of the θ₁ certificate checked for 446d1 at p = 19 and 61. Runtime under 1 s.
- Report: [synthesis/ss_389a_theory_claude_audit.md §7](../../synthesis/ss_389a_theory_claude_audit.md).
