# Ordinary twist certificates and mutually detecting conductors

The four field/coefficient pairs below all have analytic cyclotomic invariants \((\lambda,\mu)=(1,0)\) for \(E^D/\mathbf Q\). PARI evaluates the twisted \(p\)-adic \(L\)-function on the level-389 model. The twist conductors are 47,069 and 140,429, and the Tamagawa products are four and one respectively. Each twist has rank bounds \([1,1]\), trivial rational torsion, good ordinary reduction at the coefficient prime, and a marked \(q\)-saturated point. [PARI function contract](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellpadiclambdamu) · [Exact output](extension.txt)

| \(D\) | \(q\) | \(a_q(E^D)\) | \(c,r\) | \(v_c\) | \(v_r\) | \(\det(v_c,v_r)\) | \(\ker v_c\) |
|---:|---:|---:|---|---|---|---:|---|
| −11 | 7 | 5 | 461, 1063 | (1,3) | (0,1) | 1 | \(\langle P+2Q\rangle\) |
| −19 | 7 | −5 | 1063, 1637 | (0,1) | (1,5) | 6 | \(\langle P\rangle\) |
| −19 | 5 | −3 | 509, 599 | (1,1) | (1,2) | 1 | \(\langle P-Q\rangle\) |
| −19 | 13 | 3 | 6421, 6473 | (1,0) | (1,3) | 3 | \(\langle Q\rangle\) |

The residual representation of each twist contains \(\mathrm{SL}_2\): over the quadratic field it agrees with that of \(E\), whose division field is unramified at \(|D|\). Combine Kato's ordinary divisibility with Greenberg's absence of finite \(\Lambda\)-submodules and the global restriction injection, as detailed in the [main report](../../../synthesis/frontier_twoprime_kolyvagin.md). This bounds the residual twist Selmer dimension by one. The twist point attains the bound. Together with the independently certified rational plus dimension two and the primitive residual Heegner system in the main report this gives a nonzero class at either conductor, detected by the other. Both twist reductions were checked in each row. The \(q=5,r=599\) common exponent is two, and the result uses its mod-five reduction. The other listed auxiliary primes have common exponent one.

At 7 these fields both pass the coefficient-discriminant coprimality condition that excluded \(-7\). The coefficient prime is inert over \(-11\) and split over \(-19\). Zhang's ordinary residual primitivity theorem applies to \(E\) and asks for \(q\nmid D_KN\). Here \(N^-=1\), \(N^+=389\), and Kodaira type \(I_1\) gives the required residual ramification at 389. This input concerns the original curve and field, whereas the cyclotomic computation above concerns the twist over \(\mathbf Q\). [Zhang, Theorem 1.1](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=5)

Replay with the same `BSD_GP` setting as [the census](README.md). All four comparison runs succeeded using a 55-second limit per GP process and an 80-second wrapper.

```powershell
python -c "import subprocess,sys; sys.exit(subprocess.run([sys.executable,'verified_data/frontier_twoprime_kolyvagin/fields/extension.py','--verify'],timeout=80).returncode)"
```

[Registered questions](extension_questions.md) · [GP program](extension.gp) · [Driver](extension.py)
