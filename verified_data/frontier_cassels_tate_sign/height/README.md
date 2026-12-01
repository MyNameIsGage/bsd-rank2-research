# What the historical height matrix measures

## 1050c1 has an empty height matrix

The literal Cremona label 1050c1 denotes the minimal model \([1,1,0,5250,112500]\). PARI finds conductor 1050, algebraic rank bounds \([0,0]\), torsion of order 2 and Tamagawa numbers \(2,2,2,1\) at \(2,3,5,7\). Its discriminant is negative, so its full real period equals its positive connected period. The exact plus modular symbol on \(\{\infty,0\}\) gives \(L(E,1)/\Omega=2\). The positive value also certifies analytic rank zero. [GP input and assertions](literal1050.gp) · [GP output](literal1050.txt) · [Cremona table](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allbsd/allbsd.00000-09999) · [PARI's period and modular-symbol convention](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

Miller's Theorem 1.2 and Table 9 apply. The conductor-1050 exception is class \(o\) at 5. Thus the classical rank-zero BSD equality gives the *actual* \(\#\Sha=2\cdot2^2/8=1\) on class \(c\). At \(q=11\) we have \(a_{11}=-4\), \(\#E(\mathbf F_{11})=16\) and good ordinary nonanomalous reduction. Kummer exactness gives \(\dim\operatorname{Sel}_{11}=0\). Both the determinant of the empty localization matrix and the graded volume equal 1, and the full-period empty-support digit gives \(\kappa=+2=8/2^2\bmod 11\). At 5 the conductor exponent is 2 and reduction is additive. The exact rational modular-symbol value still reduces to 2 modulo 5. Applying a good-ordinary comparison at 5 would violate its hypotheses. [Miller, Theorem 1.2](https://arxiv.org/pdf/1010.2431#page=2) · [Table 9](https://arxiv.org/pdf/1010.2431#page=23)

## 1058c1 is the published comparison

Mazur–Rubin Example 9.1.3 specifies \(E:y^2+xy+y=x^3+2\), \(P=(-1,1)\), \(Q=(0,1)\), \(\chi(\gamma)=6\), and \(\theta=\gamma-\gamma^{-1}\). Its matrix is printed mod \(125\) in the basis \((P,Q)\). Write \(T=\gamma-1\), \(z=\log_5(6)\), and \(G\) for the ordinary bilinear height matrix divided by \(z\), the coefficient of \(T\). In the augmentation ideal \(I=(T)\), \(\theta=2T\bmod I^2\). The reproducible coefficient of \(\theta\) in this convention is \(G/2\). PARI at working precisions 8 and 12 and the previous independent sigma computation give the following residues. The mixed entry already distinguishes the two arrays modulo 5. [Mazur–Rubin §9.1 and Example 9.1.3](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=30) · [GP comparison](historical1058.txt) · [Independent sigma calculation](../../frontier_kolyvagin_and_preprint/ct2834/mr1058.md)

| Matrix mod 125 | First diagonal | Mixed | Second diagonal | Determinant |
|---|---:|---:|---:|---:|
| \(G\) on \((P,Q)\) | 68 | 12 | 26 | 124 |
| \(G/2\) on \((P,Q)\) | 34 | 6 | 13 | 31 |
| \(G\) on \((P,P+Q)\) | 68 | 80 | 118 | 124 |
| Printed | 33 | 105 | 83 | 89 |

The printed regularity and discriminant sign survive this discrepancy. The last determinant and the \(\theta\)-determinant are both nonzero squares modulo 5. No integral unimodular change of the rational generators transforms the latter matrix to the printed matrix, since that operation preserves the determinant modulo 125.

## A reconstruction and a fourth-digit test

Stein's September 2005 source computes the Mazur–Stein–Tate quadratic height \(h_p(X)=p^{-1}m^{-2}\log_p(\sigma(mX)/d(mX))\). The associated polarization with diagonal \(h_p(X)\) has Gram matrix \(-zG/(2p)\) at \(p=5\). The active bilinear formula in the archived regulator routine uses diagonal \(-2h_p(X)\) and automatically obtains a basis from Magma. The archived comments preserve the alternative polarization. Its two printed regulator examples agree with the point-height convention. On 37a1 at 5 the example gives 47 mod 125 while the active pairing gives 31. On 389a1 at 7 the example gives 124 mod 343 while the active determinant gives 153. The distinction can therefore be detected independently of 1058c1. At 5 the two conventions have factors 7 and 111 mod 125 relative to \(G\). Their determinants 76 and 54 each differ from the printed 89, including after any unimodular integral basis change. [MST, §§1, 2.1 and Algorithm 3.4](https://williamstein.org/papers/pheight/pheight.pdf) · [Stein's source, lines 710–826](https://wstein.org/papers/pheight/magma/padic_height.m) · [GP controls](historical1058.txt)

There is a specific reconstruction of all three printed entries. First take the polarized MST point-height matrix on \((P,P+Q)\). This is a natural candidate for an automatically selected basis since the generators in Cremona's table are \(P\) and \(-(P+Q)=(1,1)\). Next scale by \(5/\chi(\theta)\), where evaluation at the cyclotomic character gives the exact value \(\chi(\theta)=6-6^{-1}=35/6\). The resulting theoretical factor relative to \(G\) is
\[
c=-\frac{\log_5(6)}{2(6-6^{-1})}.
\]
It gives \(c=6\bmod125\) and
\[
c\,U^t G U =
\begin{pmatrix}33&105\\105&83\end{pmatrix}\pmod{125},
\qquad U=\begin{pmatrix}1&1\\0&1\end{pmatrix}.
\]
On the stated generators the same candidate would give mixed entry 72. The hypothesis thus accounts for both the scale and the basis choice needed to fit these digits. [GP derivation and tests](historical1058.gp) · [Cremona generators](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999)

Finite-character evaluation does not descend to \(I/I^2\) with this precision. For example \(T^2\) is zero in that quotient but evaluates to 25. The reconstruction is therefore a possible explanation of the historical numbers and supplies no conversion factor for a BSD calculation in \(I/I^2\). The authors' original 1058c1 run would discriminate the explanations. Our candidate predicts \(c=381\bmod625\), with diagonals \(283,333\) and mixed entry 105. A constant factor 6 predicts diagonals \(408,458\) and the same mixed entry. The paper gives only three digits, and the public general-purpose source supplies no 1058c1 driver. The historical procedure remains unconfirmed. [Two-precision transcript](historical1058.txt) · [Public source archive](https://wstein.org/papers/pheight/magma/)

For replay from this directory, run `python -B replay.py /path/to/gp`. Each of the two GP processes is limited to 75 seconds. The calculations require no network access, external curve database or Magma. The GPL source above was inspected as historical evidence, never executed or redistributed. Its SHA-256 was `d2130be0c21f0ffb45cacc5b0956dc90ff57da3e6e3e14b146b2fbcb251a8349`. [Probe questions](plan.md) · [Runner](replay.py) · [Archive license note](https://wstein.org/papers/pheight/magma/README.txt)
