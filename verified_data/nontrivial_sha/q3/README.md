# The 3-Selmer group of 53295337.a1 and its first 50 split primes

30 November 2026. On \(E:y^2+xy=x^3-x^2+94x+9\) the ordinary 3-Selmer group contains four explicitly independent classes. Two are the rational points \(P=(0,3)\), \(Q=(8,31)\). Two algebraic units give independent classes modulo those points. At the auxiliaries \(13,31\), the resulting strict lifts have nonzero localization at all of the first 50 good primes splitting in \(\mathbf Q(E[3])\). For each of these primes, the image of the relaxed Selmer group in the singular quotient has dimension less than two.

The separate signed-Iwasawa bound gives \(\dim_{\mathbf F_3}\operatorname{Sel}_3(E)\le4\). Together with the explicit classes and the algebraic rank two, this gives \(\Sha(E/\mathbf Q)[3]\simeq(\mathbf Z/3)^2\) and makes the strict ranks below exact. Higher 3-power torsion would require additional information. [Signed-bound computation](../signed_bound.py) · [Signed-bound receipt](../signed_bound.json)

## The four global classes

The integral short equation is \(Y^2=X^3+aX+b\), with \(a=1501,b=2078\), \(X=4x-1,Y=8y+4x\). The slope of the tangent at a flex is \(w=(3X^2+a)/(2Y)\). It satisfies \(w^2=3X\). Set \(u=(w+1)/2\). The nonzero 3-torsion points form one orbit with field \(K=\mathbf Q[u]\) of degree eight and equation

\[
u^8-4u^7+7u^6-7u^5+1693u^4-3379u^3+6040u^2-4351u-236639=0.
\]

Negation on the generic flex sends \(u\) to \(1-u\). For a rational point \((X_0,Y_0)\) used here, the normalized descent element is \(Y_0-Y-w(X_0-X)\). This is the monic tangent, with polar coefficient \(-1\) at the origin. In the notation of Schaefer–Stoll §10, the correcting factor \(c\) is \((2Y)^2 X^3\), since the intercept of the flex tangent satisfies \((Y-wX)^2-b=X^3\). Their \(cF(X_0,Y_0)\) differs from this monic tangent by the cube \((2YX)^3\). The global elements \(A_1,A_2\) are the eight rational coefficients of each polynomial in \(u\) in the fixed-input file. [Explicit representatives](explicit_elements.gp) · [Schaefer and Stoll, §10](https://ftp.mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf#page=24)

The standalone certificate verifies the complete membership test in that section for each element.

- Its principal ideal equals \(\mathcal O_K\), so its valuation is zero at every finite prime, and its norm under \(u\mapsto1-u\) equals one.
- For the affine flex lines, put \(m=z/3\), \(B=\mathbf Q[z]/(z^8+162az^4-2916bz^2-2187a^2)\), \(t=-(m^4+a)/(2m)\). The three intersections of the line \(Y=mX+t\) have \(X\)-polynomial \(X^3-m^2X^2+(m^4+2a)X-a^2/(3m^2)\). The certificate checks the equation of the curve and the defining polynomial of \(u\) in this cubic algebra over \(B\). For both units it finds an exact cube root in \(B\) of the norm down this cubic algebra and checks its cube equals the norm.
- The product of Tamagawa numbers is one, so the only local membership test in §10.1 is at 3, even though \(E\) also has bad reduction at 53,295,337. The unique place of \(K\) above 3 has \(e=8,f=1\). Good reduction and \(\#E(\mathbf F_3)=4\) give \(\dim E(\mathbf Q_3)/3=1\). The tangent value of \(P\) is a local noncube. Those of \(A_1/P\) and \(A_2/P^2\), in multiplicative descent notation, are local cubes by PARI's number-field local power test.

The four independent evaluations already prove the lower bound and the existence of actual 3-torsion in Sha. All arithmetic in these tests is exact. The fixed-input verifier uses no class-number or unit-group completeness claim. [GP membership verifier](lower_certificate.gp) · [Successful output](lower_certificate.log)

## Local matrices

At each prime used for a row, a rational flex corresponds to a root \(u_0\) of the octic. After removal of any cube valuation, raise the unit part of an element to \((p-1)/3\) in the residue field. Record its discrete logarithm in the cube roots of unity to the smallest nontrivial cube root of one. At a split prime pick two independent flexes, the smallest root and the smallest remaining root outside its negation pair. These evaluations give coordinates for the unramified local Kummer image by the Weil pairing. The two auxiliaries have just one rational flex line each and \(p\equiv1\bmod3\). Their single rows give coordinates for the full one-dimensional local images.

| Prime | Root \(u_0\) | \(P\) | \(Q\) | \(A_1\) | \(A_2\) |
|---:|---:|---:|---:|---:|---:|
| 13 | 0 | 1 | 2 | 0 | 1 |
| 31 | 14 | 1 | 0 | 0 | 1 |
| 193 | 4 | 1 | 0 | 2 | 0 |
| 769 | 181 | 0 | 2 | 1 | 2 |

The determinant is \(2\bmod3\). The \(P,Q\) minor at \(A=\{13,31\}\) is \(1\bmod3\). Hence \(P,Q\) span \(E(\mathbf Q)/3\), and the strict representatives of the two Sha classes are \(D_1=A_1,\ D_2=A_2+2P\) in additive notation. Poitou–Tate identifies the relaxed singular image with the annihilator of the strict localizations. The signed upper bound makes \(D_1,D_2\) a basis of the strict group at \(A\), so the two ranks sum to two. The non-surjectivity at all 50 primes already follows from this explicit pair on its own.

| Strict rank | Singular-image rank | Count | Example \(r\) | Example strict matrix, rows indexed by flex |
|---:|---:|---:|---:|---|
| 0 | 2 | 0 | | |
| 1 | 1 | 25 | 193 | \(\left(\begin{smallmatrix}2&2\\2&2\end{smallmatrix}\right)\) |
| 2 | 0 | 25 | 811 | \(\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)\) |

The 50 primes start at 193 and end at 23,311. The machine-readable rows contain the chosen roots, the root of unity, the four ordinary columns, both strict columns and each rank. The Python computation uses rational arithmetic, Hensel lifting and cubic residue symbols. PARI separately enumerates every good prime to the endpoint with two cyclic factors of order divisible by 3 in \(E(\mathbf F_r)\). At all 102 selected embeddings PARI tests the 408 local cube classes using prime ideals and local number-field arithmetic. The implementations share the global representatives, the embedding convention and the local descent theorem. [Fifty matrices and auxiliaries](localizations.json) · [Independent finite-field and local tests](verify_local.py) · [Verification log](verify_local.log)

## Replay

Run the following in this directory in PowerShell. The first script reads the fixed coefficients locally. The last command independently checks the output of the second.

~~~powershell
$gpExe = 'C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe'
& $gpExe -fq lower_certificate.gp
python localize.py
python verify_local.py $gpExe
~~~

The run used PARI/GP 2.19.1 and Python 3.13. The optional discovery script uses an octic class-group and unit search to propose six anti-invariant elements. Its first two give the fixed certificate. An attempted Magma run on the public curve reached the online calculator's 60-second limit. Neither its partial output nor the provisional class-group computation supplies the upper bound. [Discovery script](descent.gp) · [Discovery transcript](descent.log) · [Calculator response](magma-grh-response.xml)

Stein reported this specific curve and a numerical BSD quotient of 9 in 2008. The explicit descent and localization receipts establish fixed-curve results. Historical priority for the algebraic computation has not been established. [Stein's original note](https://389a.blogspot.com/2008/11/gross-zagier-hilbert-class-polynomials.html)
