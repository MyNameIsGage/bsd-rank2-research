# Multi-field arithmetic and fixed-prime calibrations

On \(E=389\mathrm a1\), write \(P=(0,0)\) and \(Q=(1,0)\). The cutoff is \(c\le5000\). The run scanned 372 triples of field, coefficient prime and admissible conductor. The classical split-level Heegner hypothesis holds for \(-7,-11,-19\), all with class number one, twist rank bounds \([1,1]\), and trivial rational twist torsion. For \(-23\), the symbol \((-23/389)=-1\), the class number is three, and both twist rank bounds are zero. That field is outside this split-level construction. For \(D=-7,q=7\), the discriminant is divisible by \(q\), outside the coprime setup used here.

## Computed local quotients

For each eligible inert \(c\), the script checks \(q\mid\gcd(c+1,a_c)\) and records \(m_c=v_q(\gcd(c+1,a_c))\). The groups of rational points on \(E\) and its twist have respective orders \(c+1-a_c\) and \(c+1+a_c\). Each has cyclic \(q\)-Sylow, as follows from Frobenius's distinct residual eigenvalues \(1,-1\), and the script checks this from PARI's invariant factors at every prime. Thus \([\#G/q]X\ne O\) detects \(X\notin qG\), even when \(q^2\mid\#G\). The script checks the equivalent order test independently for the twist point. Divisibility at 19 in the \(-7\) twist, for example, distinguishes order 25 from order five.

The normalized row \(v_c=(dP,dQ)\) is the localization functional on the rational Kummer plane up to a nonzero scalar. We use an exact discrete logarithm in its order-\(q\) image to normalize its first nonzero entry to one. The columns in [rows.csv](rows.csv) also give the local order of the twist generator \(U_D\), obtained by saturation through 20. This suffices at every coefficient tested. Each pair of entries below counts primes where both rational and twist images survive, followed by all admissible primes. Parentheses mark tests without a directly published reference used in this computation.

| \(D\) | \(q=3\) | \(q=5\) | \(q=7\) | \(q=11\) | \(q=13\) |
|---:|---:|---:|---:|---:|---:|
| −7 | 46/82 | 19/24 | excluded | (1/2) | (2/2) |
| −11 | 61/92 | 24/29 | (9/10) | outside scan | (2/2) |
| −19 | 55/93 | (23/26) | (9/9) | outside scan | (0/1) |
| −23 | excluded | excluded | excluded | outside scan | excluded |

## Calibration on five field/coefficient pairs

Let \(t_c\) denote the survival of the chosen minus Kummer point. The following genuine Heegner readouts \(z_{a,r}\ne0\) are from Stein. They involve the **conductor** \(a\) and the **detector** \(r\). For each row, this run verifies \(t_a=t_r=1\), \(m_a=m_r=1\), and independence of \(v_a,v_r\). [Stein, Table 8.2 and Theorem 5.11](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=29)

| \(D\) | \(q\) | \(a\) | \(r\) | \(v_a\) | \(v_r\) |
|---:|---:|---:|---:|---|---|
| −7 | 3 | 41 | 5 | (1,2) | (1,0) |
| −7 | 5 | 419 | 19 | (1,4) | (1,1) |
| −11 | 3 | 233 | 17 | (1,1) | (1,2) |
| −11 | 5 | 149 | 19 | (1,4) | (1,1) |
| −19 | 3 | 59 | 41 | (0,1) | (1,2) |

Here the full classical plus Selmer space is the rational Kummer plane at 3 and 5. This follows from Stein's nonzero readout and Theorem 5.11 combined with the two rational generators. The vanishing base class makes every singleton classical and its own localization zero. Under the classical conjugation, finite–singular comparison and local duality used in the parent report, a nonzero anchor class therefore spans \(\ker v_a\), and transfer against \(U_D\) gives the other independent anchor \(\kappa_r\), spanning \(\ker v_r\). At every admissible \(c\) distinct from these two anchors, test as follows.

- If \(t_c=1\) and \(v_c\ne0\), one anchor \(i\) has \(v_i\) independent of \(v_c\). Its class survives at \(c\), so nonzero pairing against \(U_D\) there forces \(\operatorname{loc}_i\kappa_c\ne0\). The own-prime condition gives \(\langle\kappa_c\rangle=\ker v_c\).
- If \(t_c=0\), pairing vanishes at \(c\) for both anchors. If \(v_c=0\), both anchor classes vanish upon localization there, giving the same conclusion. In either case the pairings at the two anchors must vanish. At each anchor, \(U_D\) survives and the relevant local factors are dual lines, so \(\kappa_c\) localizes to zero at both. Joint injectivity on the full plus plane gives \(\kappa_c=0\).

For \(m_c>1\), the claim concerns the natural residual reduction of the singleton. Both anchor comparisons have \(m_{ic}=\min(m_i,m_c)=1\). Howard's automorphism acts compatibly after coefficient reduction. His §1.7 construction assumes the \(q\)-adic representation over \(K\) is surjective. Stein gives surjectivity over \(\mathbf Q\) for these coefficient primes. The division tower is unramified at \(|D|\), where \(K\) is ramified, so restriction to \(K\) preserves the image. [Howard, Lemma 1.7.3 and Proposition 1.7.4](https://arxiv.org/pdf/1202.6340#page=21) · [Stein, Proposition 8.1](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf)

Consequently an admissible detector \(s\ne c\) sees a nonzero class exactly when \(t_c=1\) and \(\det(v_c,v_s)\ne0\). The [calibrated singleton lines](calibrated.csv) tabulate the deduction at 320 conductors across these five pairs with 205 nonzero and 115 zero. Restricting to \(m_c=1\) gives 186 nonzero among 289 rows. The readout of a zero at one detector alone cannot decide global vanishing. For example \((D,q,c)=(-7,5,509)\) gives a global class in \(\langle P-Q\rangle\), seen at 419, while Stein reports zero at 19.

The eight rows in [stein_controls.csv](stein_controls.csv) transcribe the first four zero and first four nonzero conductors in each applicable Stein table row. The comparison is against published results known when designing the test. All 32 published zeros and all 32 published nonzeros agree with the rule. The GP computation independently evaluates the local inputs. Stein supplies the actual geometric readouts. [Full comparison](comparisons.csv)

At \(q=5,c=349\), Stein's detector at 19 changes from zero over \(-7\) to nonzero over \(-11\). The twist survives only over the latter, where \(\kappa_{349}\) spans \(\langle P+2Q\rangle\). At \(q=13,c=857\), the rational row is \((1,9)\) in all three fields. The twist point has order 897 over \(-7\) and \(-11\), but order 69 in the same order-897 group over \(-19\). This last comparison concerns local arithmetic. [Orders and changes across fields](summary.json)

## New detector candidates at 11 and 13

In the \(-7\) field at 11, the pair \(c=593,r=2749\) has covectors \((1,4),(1,3)\), determinant \(10\), and \(\ker v_c=\langle P+8Q\rangle\). The twist survives at 593 and dies at 2749. Searching on to 30,000, the first detector where the twist also survives is 5851, with row \((1,5)\), determinant one and \(\ker v_{5851}=\langle P+2Q\rangle\). At 13 the pair \(727,857\) has rows \((1,4),(1,9)\), determinant five, twist survival at both and \(\ker v_{727}=\langle P+3Q\rangle\). A geometric primitivity or reference input is needed to turn a local candidate into an actual Heegner reference. The field scan itself supplies none at 11 or 13. [Extended scan at 11](q11_extension.csv)

## Reproduction

From the Codex worktree with Python 3.10+ and PARI/GP available, set `BSD_GP` to the executable if it is absent from PATH, then run the following command. Each PARI subprocess has a 45-second timeout. The Python command enforces an 80-second wall limit for the whole replay. It compares all generated receipts with their checked-in versions.

```powershell
python -c "import subprocess,sys; sys.exit(subprocess.run([sys.executable,'verified_data/frontier_twoprime_kolyvagin/fields/run.py','--verify'],timeout=80).returncode)"
```

[Questions registered before computing](questions.md) · [PARI program](fields.gp) · [Driver and comparison](run.py)
