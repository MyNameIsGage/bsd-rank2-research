# A length-two unit with exponent-25 Tate–Shafarevich group

For 423801.ci1 at 5, the full-period mixed integer at \(11\cdot41=451\) is **−311132**, giving digit **3**. The two singleton integers are −5090 and −11440, both zero modulo 5. The empty support gives exactly \(L(E,1)/\Omega=10000\). These are independent calculations for the curve in Kim §8(5). [Integer bins and period enclosure](check.json) · [Local arithmetic](local.txt) · [Kim, §8(5)](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=36)

The cyclic reduction groups at 11 and 41 have orders 10 and 40. Using respective primitive roots 2 and 6 and the finite quotient generators printed below gives the following reduced Tate pairings. Put \(T=[\#E(\mathbf F_\ell)/5]H\) and let \(b_\ell\) be the logarithm of the reduced value \(e\) to base \(\zeta_\ell=g_\ell^{(\ell-1)/5}\).

| \(\ell\) | \(H\) | \(T\) | \(e\) | \(\zeta_\ell\) | \(b_\ell\) |
|---|---|---|---:|---:|---:|
| 11 | (3,0) | (9,0) | 4 | 4 | 1 |
| 41 | (34,6) | (27,39) | 18 | 10 | 2 |

Thus \(\delta_{451}/(b_{11}b_{41})=4\bmod5\). Its square class is \(+1\), the same as the full-period prediction \(\#\Sha_{\rm an}^{(5')}\prod c_\ell/T^2=1\cdot16/1^2=1\bmod5\). The exact number 4 is the scalar when the global Selmer basis is dual to this pair's two local evaluations. Passing to another basis rescales it by a determinant square. The local calculation establishes the square class independently of this basis choice. [Pairing calculation](local.gp)

The curve has rank zero, trivial torsion, Tamagawa product 16, one real component and \(a_5=4\). Good Frobenius at 11 is nonidentity unipotent because the group of order 10 is cyclic and \(11\equiv1\bmod5\). Frobenius at 17 has nonsquare discriminant \(-52\bmod5\). Its irreducible residual representation, the transvection and the cyclotomic determinant give full residual image. The Manin constant is a 5-unit by good reduction. In Kim's Theorem 1.8, the empty support has valuation 4 and the unit at length two makes the second and limiting valuations zero. The elementary-divisor formula gives \(\Sha[5^\infty]\cong(\mathbf Z/25)^2\), just as reported in Example 8(5). Hence every element of \(\Sha[5]\) is a fivefold multiple in the primary group. For \(x=5u,y=5v\) the ordinary Cassels–Tate pairing evaluates to \(25\langle u,v\rangle=0\). The observed horizontal unit rules out using the determinant or Pfaffian of this unmodified restricted pairing as a nonzero volume. The fine structure of an integral higher pairing is a separate input. [Kim, Theorem 1.8](https://arxiv.org/pdf/2203.12159)

## Integer recognition

The model is \([0,0,1,-17034726259173,-27061436852750306309]\). Its conductor is \(423801=651^2\), and its root number is \(+1\). For \(h=2\pi/(651n)\), \(R(a)=\sum(a_m/m)e^{-hm}\cos(2\pi ma/n)\), and \(b=-(Na)^{-1}\bmod n\), the sign-paired full symbol is \(2(R(a)+R(b))/\Omega\). For \(n=1\), \(L(E,1)=2R(0)\) and the empty-support digit uses \(L(E,1)/\Omega\). The cusp denominators in the calculation are prime to \(N\). Their cusps are equivalent to 0 and map to rational torsion, which is trivial here. The curve is alone in its isogeny class. Its optimal modular degree is 23569920000. The cube-free conductor gives \(c\mid23569920000\) for the Manin constant; its possible prime divisors are among \(3,7,31\). Thus \(c\mid3^3\cdot31=837\). Real parts of periods on this one-component curve lie in \((\Omega/2)\mathbf Z\), giving the paired-value lattice \((1/837)\mathbf Z\). At \(n=1\), the integral is real, hence \(L(E,1)/\Omega\) belongs to this lattice as well. [Pinned Cremona modular degrees](https://raw.githubusercontent.com/JohnCremona/ecdata/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/alldegphi/alldegphi.420000-429999) · [Česnavičius–Neururer–Saha, Theorem 1.2](https://ems.press/journals/jems/articles/12390825)

The elliptic real period is rigorously enclosed by cubic bisection and AGM. Truncate with \(hL\ge45\) and fold the exact PARI Hecke coefficients using the weight \(z=e^{-h}\) at scale \(S=10^{30}\). Bound \(z\) by the interval exponential and verify that both endpoints give the same floor for \(Sz\). Repeated multiplication and flooring incur an absolute error \(\le2k/S\) at step \(k\). As \(|a_k|/k\le2\), the total error in the folded sum and in its subsequent coefficient floors is at most \(4(L+1)^2/S\). The cosine scale has error below \(2/S\) per entry using a degree-90 Taylor series with an interval remainder. The omitted tail is at most \(2e^{-45}/h\), using \(e^h-1\ge h\). The program checks that \(10^{-12}\) bounds the total error for every \(R\) before period division. Every resulting interval contains a unique lattice point and that point is an integer. The exact integer grids obey all Hecke marginals and Fricke symmetries. [Fourier implementation](higher.py) · [Offline audit](verify.py)

From this directory run the following commands with a local GP binary. The arithmetic program imposes a 75-second limit on every GP subprocess; the archived runs each finished in under 3 seconds. The offline audit uses standard Python alone.

~~~powershell
& $gpExe -fq local.gp
python -B higher.py $gpExe
python -B verify.py
~~~
