# Mixed derivatives for 389a1

Let $P=(0,0)$, $Q=(1,0)$ on $y^2+y=x^3+x^2-2x$. For every prime in these receipts, $D=E(\mathbf F_l)$ has cyclic, nontrivial $q$-primary subgroup, and at least one of $P,Q$ generates $D/qD$. We take $R=P$ when possible and $R=Q$ otherwise. Let $U=[\#D/q]R$, let $g$ be the least positive primitive root modulo $l$, and put $\zeta=g^{(l-1)/q}$. The two entries of $X_l$ give the reduction classes of $P,Q$ in the basis $R\bmod qD$. The reduced Tate logarithm $a_l$ is the unique exponent modulo $q$ satisfying
$$
 \zeta^{a_l}=t_q(U,R)^{(l-1)/q}.
$$
GP's `elltatepairing` supplies the unreduced pairing. At all selected primes the reduced pairing has exact order $q$. Replacing $R$ by a generator congruent to $bR\bmod qD$ multiplies $a_l$ by $b^2$ and $X_l$ by $b^{-1}$.

Write $M(a/n)$ for the integral plus modular symbol from infinity to $a/n$, with PARI's identity-component real period, and $e_l(a)=\log_g(a)\bmod q$ in $[0,q-1]$. For $n=lt$ we compute the integer
$$
 H_{lt}=\sum_{a\in(\mathbf Z/n)^\times} M(a/n)e_l(a)e_t(a).
$$
All observed residues satisfy
$$
 H_{lt}=2 a_l a_t\det(X_l,X_t)^2\pmod q.
$$
The factor 2 concerns these component-period data for 389a1. Arithmetic at finitely many primes leaves the identity for arbitrary $l,t,q$ open.

| Probe | Sample | Exact matches | Equal slopes | Elapsed |
|---|---|---:|---|---:|
| P1 | $q=5$, six primes of order valuation one | 15/15 | $131,211$ | 0.394 s |
| P2 | $q=7$, five primes of order valuation one, prospective $+2$ | 10/10 | $1429,3389$ | 68.617 s |
| P3 | $q=17$, four primes of order valuation one, prospective $+2$ | 6/6 | $5237,7243$ | 41.572 s |
| P4 | $q=5$, two primes of order valuation one and three with valuations $2,2,3$ | 10/10 | $41,1531$ | 4.297 s |
| P5 | $q=19$, R1 pair (2243,3877), $H=-160090$ | 1/1 | none | 1.587 s |
| P6 | $q=23$, R1 pair (1289,3727), $H=269830$ | 1/1 | none | 1.394 s |
| P7 | $q=29$, R1 pair (12007,18329), $H=4765778$ | 1/1 | none | 22.778 s |
| P8 | $q=31$, R1 pair (2791,9859), $H=-1541380$ | 1/1 | none | 2.599 s |

P1 and P4 share $41,61$, so these are 40 distinct unequal-slope pairs and four distinct equal-slope pairs. At $q=5$ the raw determinant and its square both give all four nonzero proportionality ratios. Inverting the Tate factors or introducing local order cofactors in P1 gives both 2 and 3. All these alternatives fail the constant-ratio test. Each plan was written before execution, with a 76-second wall-clock limit. Each receipt includes the observed elapsed time, source hashes and raw local data.

## Reproduction

From this directory on a host with Python, PowerShell 7 and PARI/GP available, pass the location of the GP executable as `$gp`:

```powershell
python run.py P1 5 6 --gp $gp
python run.py P2 7 5 --gp $gp
python extended_run.py P3 17 4 0 --gp $gp
python extended_run.py P4 5 2 3 --gp $gp
python fixed_pair.py P5 19 2243 3877 --gp $gp
python fixed_pair.py P6 23 1289 3727 --gp $gp
python fixed_pair.py P7 29 12007 18329 --gp $gp
python fixed_pair.py P8 31 2791 9859 --gp $gp
```

P1 and P2 call `mseval` directly at all contributing positive numerators up to $n/2$. The odd prime $q$ divides $(l-1)/2$ and $(t-1)/2$; the two logarithms and plus symbol therefore take the same value at $a$ and $-a$. P3 through P8 regenerate 390 integral projective Manin symbol values using GP. The compiled C# loop in `manin.ps1` sums successive continued-fraction edges with those values. Its projective coordinate at a step is the new convergent denominator divided by the previous one in $\mathbf P^1(\mathbf F_{389})$, with the infinity entry when the previous denominator is divisible by 389. The plus symbol removes the alternating sign in this coordinate. The implementation first reproduces both full integer sums $H_{41,61}=-6$ at $q=5$ and $H_{113,673}=1668$ at $q=7$ from the direct GP runs. Re-running writes the corresponding receipt and raw output, including the new elapsed time.

The primary SHA-256 receipts fingerprint the executable source and plan bytes as written on Windows, with LF internally and a final CRLF. The aggregate verifier reconstructs this line-ending convention on other checkouts. The archived C# here-string retains its original whitespace.
