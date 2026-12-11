# RC-4 receipts: rank-3 depth-2 lemma for c_3; hypotheses at (5077a1, 661)

The report is [`synthesis/rank3_c3_lemma.md`](../../synthesis/rank3_c3_lemma.md). Everything was run with PARI/GP 2.19.1 from this directory.

| Script | Log | What it checks | Result |
|---|---|---|---|
| `audit_c3.gp` | `audit_c3.log` | (0) Birch-twist normalization of $s=x^+/\Omega_0$. Then at $p=7,11$, $c_3\bmod p^2$ by (A) brute-force depth-3 sum, (B) the depth-2 lemma (full and paired), (C) raw moments, (D) `mspadicseries`/2; plus $c_0..c_2$ and $(1-\alpha^{-1})^2R_\gamma$ | Twist ratio 1.000… ($D=5,8$). $c_3\equiv30$ ($p=7$) and $32$ ($p=11$) by all methods; $c_0=c_1=c_2=0$; $M_1=M_2=0$; BSD product equal mod $p^2$. Needs about 8 GB of PARI stack for (D) at $p=11$ |
| `hyp661.gp` | `hyp661.log` | Prop. 2.1 / Lemma 2.2 hypotheses at $p=661$; $\alpha$, $(1-\alpha^{-1})^2$, $R_\gamma\bmod p^3$; predicted $c_3$; $\#\Sha_{\rm an}$ | Surjective via $\ell=5077$, $\ell'=11$; $(1-\alpha^{-1})^2\equiv211382$; $R_\gamma\equiv660p+361p^2$; predicted $c_3\equiv138p$; $\#\Sha_{\rm an}=1.000$ |
| `integrality.gp` | `integrality.log` | $s$ values on all Manin generators; Manin constant | 845/845 integral, content 1; Manin constant 1 |
