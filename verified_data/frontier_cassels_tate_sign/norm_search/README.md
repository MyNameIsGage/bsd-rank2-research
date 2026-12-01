# Norm preimage tests on 2834d1

Let \(M/L\) be the cyclic extension of degree five from the two marked coverings, and \(c=1/F(T)\) the known right-hand side. Two independent finite tests exclude the 145 trial elements as generators of a multiplicative norm preimage and exclude every proper-factor transfer from their shifted norm polynomials. The existence of a norm preimage follows from local solubility and Brauer reciprocity. No specific preimage is supplied by these families. [Exact scalar and fields](../cyclic_fields/README.md) · [Registered tests](plan.md)

| Split prime | Compatible embeddings | Rank of norm logarithms | Rank with target | Candidates with an irreducible specialization | Number of irreducible embeddings per candidate |
|---:|---:|---:|---:|---:|---:|
| 240631 | 240 | 73 | 74 | 145 of 145 | 34–59 |
| 331031 | 240 | 73 | 74 | 145 of 145 | 33–64 |

These are the first two rational primes congruent to 1 modulo 5 splitting both field polynomials completely into distinct linear factors. The only prime divisors of their polynomial discriminants are 2, 7, 13, 19 and 23, all outside this congruence class. At each prime we fixed one of the five row-11 roots as the initial root and ordered the remaining four in all 24 ways. For each cycle the Vandermonde sign determines the common quadratic embedding. Two choices of the quartic root \(b\) and five choices of the row-5 root \(a\) give ten compatible embeddings of the second field. All candidate values and the target were units in all 480 embeddings. [First prime](240631.json) · [Second prime](331031.json)

## The 145 candidates

Write \(r,s,t\) for consecutive row-11 roots in the chosen first cycle and let \(H\) be its hyperplane divisor. The 46 low-degree field elements are forty translates \(r+e+k\), with \(e\) ranging over \(0,\pm a,\pm b,a+b,a-b,ab\) and \(-2\le k\le2\), and six further elements \(r+as,r+bs,rs+a,rt+b,r^2+a,r^2+b\).

For the 99 geometric elements, choose \(D\) among the one-step difference, two-step difference and \(H-5R_i\) at the current root. Choose \(U\) among \(T,\sigma T,T+\sigma T\). Record the two coordinates of each of \(D,D+U,D-U\), followed by \(dx=x_U-x_D\), \(dy=y_U-y_D\), and the numerator and denominator of the difference between the tangent slope at \(D\) and the chord slope from \(D\) to \(U\). The last element is \((y_{D'}-y_D)dx-(x_{D'}-x_D)dy\), where \(D'\) is the next one-step difference. The global rational functions have the same normalizations in every embedding. [Ordered column names](columns.json) · [PARI implementation](test.gp)

## Multiplicative spans

For a candidate \(u\), each row contains the mod-five discrete logarithm of \(\prod_{i=0}^4\tau^i u\). We use the character \(x\mapsto x^{(p-1)/5}\), taking logs in the basis formed by the same power of PARI's `znprimroot(p)`. Global exponents must work simultaneously across all 240 embeddings. The logged target is the last column. Each prime supplies a row vector which annihilates all 145 trial columns and pairs to one with the target. The Python driver checks these certificates directly. Any factor in \(L^\times\) in a candidate for \(\lambda\) contributes a fifth power to its norm. A fifth power in \(M^\times\) also leaves the mod-five test unchanged. These exclusions cover the resulting larger multiplicative family. [First certificate](240631.json) · [Second certificate](331031.json)

As a scope check, independently allow arbitrary logarithms on all 20 directed ordered pairs of first roots for each fixed second-field embedding. The incidence matrix of the 12 compatible directed cycles against those edges has rank 12 at each of the 20 second-field embeddings at both primes. The test therefore gives no general obstruction for functions of an ordered pair of first roots. [Incidence ranks](edge-incidence.json) · [Replay](edge.py)

## Proper-factor transfer

For a single trial \(u\) consider \(P_u(Z)=N_{M/L}(Z-u)-c\). A root over an extension \(L'/L\) of degree \(d<5\) would give \(z-u\) of norm \(c\) over \(L'\). Since \(d\) is prime to five, \(M\) and \(L'\) are linearly disjoint over \(L\). Taking the other norm in the compositum gives an element \(m\in M^\times\) with \(N_{M/L}m=c^d\). Bézout applied to \(d,5\) then produces a preimage of \(c\) using \(m\) and \(c\).

We factored all 69,600 specialized quintics. Each of the 145 candidate polynomials has an irreducible reduction at both primes. Since these quintics are monic and integral at the chosen embeddings, one irreducible reduction proves irreducibility over \(L\). This also excludes every \(u+v\) with arbitrary \(v\in L\) because translating \(Z\) preserves irreducibility. For every candidate and each prime the receipt gives the five reduced conjugates, the exported \(c\), the monic polynomial and its embedding key. Python reconstructed each polynomial and proved irreducibility independently by checking that the degree-five polynomial divides \(Z^{p^5}-Z\) but does not divide \(Z^p-Z\). Its irreducible factors can therefore only have degrees one or five, and they cannot all have degree one. [First factorization receipt](factor-240631.json) · [Second factorization receipt](factor-331031.json)

```powershell
$dir='verified_data/frontier_cassels_tate_sign/norm_search'
python -B "$dir/run.py"
python -B "$dir/edge.py"
python -B "$dir/factor.py"
```

The three replays use local PARI/GP and the previously verified field and cocycle data. Each GP process has a 75-second wall timeout.
