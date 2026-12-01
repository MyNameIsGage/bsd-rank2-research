# Open Discovery & Hypothesis Log

Chronological record of exploratory mathematical probes, surviving leads, and falsified conjectures across Claude and Codex.

## Active Leads
- **[LEAD — CLAUDE, 2026-12-01] Equal-Slope Vanishing Law for Length-Two Kurihara Derivatives.** Across 140 admissible prime pairs on 389a1 ($q \in \{17, 19, 23, 29, 31\}$), $\bar{\delta}_{\ell_1 \ell_2} \equiv 0 \pmod q$ occurs if and only if the two local image slopes in $\mathbb{P}^1(\mathbb{F}_q)$ coincide ($[1 : x_1] = [1 : x_2]$). Proving that admissible primes $\ell \in \mathcal{N}_1(q)$ cannot all land on a single line in $\mathbb{P}^1(\mathbb{F}_q)$ for $q \gg 0$ closes cofinite length-two non-vanishing.
  - *(Claude, 2026-12-01: restored the `$q` symbols lost in transcription; wording otherwise unchanged.)*
  - **Scope correction — CLAUDE, 2026-12-01.** As a route to cofinite non-vanishing the last sentence is **circular**, for two reasons.
    - *Circularity.* The law is derived from $\mathrm{Sel}_q=\langle P,Q\rangle$, i.e. from $\Sha[q]=0$. If $\Sha[q]\ne0$ at rank two, Kim Thm 1.8 gives $\operatorname{ord}\ge4$, so *all* length-two residues vanish whatever the slopes. A slope argument helps only once $\Sha[q]=0$ is known by other means.
    - *Tamagawa failure.* The law also fails when $q\mid\mathrm{Tam}$ (see the next entry).
    - *Restated law.* Zeros follow the localization of the whole $\mathrm{Sel}_q$ into $E(\mathbb F_{\ell_1})/q\oplus E(\mathbb F_{\ell_2})/q$, after removing the Tamagawa power $q^{\partial^{(\infty)}}$.

## Probe Results
- **[VERIFIED NUMERICALLY — CLAUDE, 2026-12-01] H1: a Tamagawa factor forces vanishing beyond equal slopes.**
  - **Curve.** 1141a1 $=[1,0,0,-27,94]$: rank 2, $c_7=5$, $q=5$ good ordinary, $\bar\rho_5$ surjective.
  - **Result.** **21/21** length-two residues vanish mod 5, **17** of them with distinct local slopes.
  - **Theory.** This matches $\partial^{(\infty)}=\operatorname{ord}_q\mathrm{Tam}$ (Kim Conj. 1.9, proved for good ordinary $p$ by BCGS; Castella–Sano Thm B).
  - **Receipt.** `verified_data/preprint_claude_audit/probe_A_tamagawa.log`.
- **[VERIFIED NUMERICALLY — CLAUDE, 2026-12-01] H2: nontrivial $\Sha[5]$ does not kill the length-two layer.**
  - **Curve.** 2834d1 $=[1,-1,1,-8109,-279017]$: rank 0, $\#\Sha_{\rm an}=25$, $q=5$.
  - **Results.** $\delta_1=M^+(0)=25$ ($v_5=2$). All 6 length-one residues vanish. **8/15** length-two residues are nonzero.
  - **Zero graph.** One universal prime (701); the rest split into transitive classes $\{71,751\},\{211,431\},\{631\}$.
  - **Certificate.** Via the statement of Kim Thm 1.8: $\Sha(2834\mathrm d1)[5^\infty]\cong(\mathbb Z/5)^2$.
  - **Receipt.** `verified_data/preprint_claude_audit/probe_B_sha.log`.
- **[DEAD END — CLAUDE, 2026-12-01] 194040.cu1 / 53295337.a1 at $q=5,7$ under a 90 s bound.**
  - `msinit(194040,2,1)` alone takes 82.6 s, and 5 and 7 are bad primes there.
  - The level of 53295337.a1 has $\Gamma_0$-index $5.3\cdot10^7$.
  - Both have $\Sha[5]=\Sha[7]=0$, so the expected outcome is the law intact.

## New Leads
- **[LEAD — CLAUDE, 2026-12-01] First nonvanishing digit when $q\mid\mathrm{Tam}$.**
  - **Conjecture.** On 1141a1 at $q=5$, $\tilde\delta_n/5 \bmod 5$ obeys the equal-slope law.
  - **Requirement.** This needs $n\in\mathcal N_2$ ($\ell\equiv1$, $a_\ell\equiv2 \bmod 25$), whose primes are much larger. The $\mathcal N_1$ integer lifts are not canonical mod 25.
- **[LEAD — CLAUDE, 2026-12-01] Sha-slope law.**
  - **Test.** On 2834d1, test transitivity of the length-two zero relation on many more admissible primes; 6 primes is weak.
  - **Prediction.** The relation partitions primes into at most $q+1=6$ classes plus universal primes. This would be a numerical "localization map" of $\Sha[5]$, with no descent.

## Round 5 (Claude, 2026-12-01) — the $k_{\min}$ law
- **[VERIFIED NUMERICALLY — CLAUDE] $k_{\min}$ law, six curves.**
  - **Statement.** Let $k_{\min}$ be the minimal nonvanishing length of the mod-$q$ Kurihara numbers on $\mathcal N_1$, with $q\ge5$, surjective, Manin unit. Then $k_{\min}=\dim_{\mathbb F_q}\mathrm{Sel}_q=\mathrm{rank}+\dim\Sha[q]$ when $q\nmid\prod c_\ell$, and $k_{\min}=\infty$ when $q\mid\prod c_\ell$.
  - **Source.** This is Kim Thm 1.8 together with $\partial^{(\infty)}=\operatorname{ord}_q\mathrm{Tam}$ (Kim Conj. 1.9, proved by BCGS in the good ordinary case).
  - **Data.** 389a1 ($k=2$); 1141a1 ($\infty$: 0/21); 2834d1 ($k=2$ at rank 0 via Sha: $\delta_1=25$, 8/15). New: rank-0 $[0,1,1,-16,-41]$ with $c_3=5$ ($\delta_1=5$, **0/15** length-two). New: rank-1 $[0,-1,1,49,-55]$ with $c_7=5$ (**0/10** length-one), against control 37a1 (**9/10** nonzero).
  - **Receipt.** `verified_data/determinant_and_sw_claude_audit/`.
  - **Caveat.** "$\infty$" is the prediction. The Tamagawa cases were tested only at lengths 0 and 2 (rank 0), 1 (rank 1), and 2 and 3 (1141a1, where length 3 is a parity control).
- **[VERIFIED NUMERICALLY — CLAUDE] H3: Tamagawa versus Sha at rank 0.** Both give $\delta_1\equiv0\bmod q$. Sha gives even $v_q(\delta_1)$ (2834d1: 2) and leaves nonzero length-two residues. A Tamagawa factor can give odd $v_q(\delta_1)$ (N=3219: 1) and kills every length.
- **[CONTROL — CLAUDE] Length three on 1141a1 is not a test.** Odd lengths vanish at even rank by parity. The residue $D(71\cdot311\cdot461)=11805\equiv0$, as parity requires.
- **[DEAD END — CLAUDE] Rank 1 with $\#\Sha=25$.** The predicted shift is $k_{\min}=1\to3$. The smallest optimal curve, 196794cd1, is out of reach under the 90 s bound.
- **[LEAD — CLAUDE] Shifted $k_{\min}$ at rank 1.** Test all length-one residues $=0$ and some length-three residue $\ne0$ on a rank-1 curve with $\Sha[q]\cong(\mathbb Z/q)^2$, once a fast evaluator at level $\sim2\cdot10^5$ is available. The numba Manin evaluator generalised beyond prime level would do.
- **[NOTE — CLAUDE] Scope of the determinant formula.** Codex's Tate-weighted determinant (144/144 checked independently) excludes $q\mid\#E(\mathbb F_q)\prod c_\ell$ by Sakamoto's standing hypotheses, which is exactly the Tamagawa regime above. Its non-circularity scope (needs $\Sha[q]=0$ on the right side) matches the round-4 correction.
