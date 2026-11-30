# 194040.cu1 at 2, 30 November 2026

The strict Selmer group for the three auxiliary primes \(A=\{1013,1033,1069\}\) has dimension two. Its joint restriction field over \(K=\mathbf Q(E[2])=\mathbf Q(\sqrt{110})\) is \(F=K(\sqrt{385},\sqrt{-1})\). Surjectivity of the full relaxed singular map has relative natural density **\(1/4\)** among eligible \(K\)-split primes. **12 of the first 50** are surjective. The two-dimensional residual representation is reducible on this curve, and its strict Selmer classes take values in a common line on restriction to \(G_K\). This accounts for the difference from the \(1/16\) benchmark for a full joint image.

## Curve and descent

The minimal model is \(y^2=x^3-456382227x-3752677112114\), with conductor \(194040\) and discriminant \(4260366878423040\). It is Cremona **194040co6**, LMFDB **194040.cu1**. Take \(P=(255990,129052966)\), \(Q=(618065/16,385385049/64)\), \(T=(-12334,0)\). PARI/GP 2.19.1 verifies the points, rational torsion group \(\langle T\rangle\simeq\mathbf Z/2\), and the exact rank bounds \([2,2]\) with \(P,Q\) supplied. The auxiliary determinant below also verifies that \(P,Q,T\) span modulo 2. The 2-division cubic factors as

\[
(x+12334)(x^2-12334x-304254671).
\]

The quadratic factor has discriminant \(3528^2\cdot110\). PARI returns five basis covers \(s_1,\ldots,s_5\) for \(\mathrm{Sel}_2(E)\). Hence the global Kummer exact sequence gives \(\dim\Sha[2]=5-3=2\). The third entry of \(\operatorname{ellrank}\) is also two, the dimension of \(\Sha[2]/2\Sha[4]\). Thus there is no element of order four, and the exact 2-primary subgroup is \((\mathbf Z/2)^2\). These are unconditional 2-descent and pairing outputs in the PARI documentation. The analytic order four in the catalogue is a separate quantity. [Cremona curve data](https://github.com/JohnCremona/ecdata/blob/master/curvedata/curvedata.190000-199999) · [PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) · [PARI ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

## The five covers and their common line

In the PARI basis and order recorded by [descent.gp](descent.gp), each cover is \(y^2=f_i(t)=a_i t^4+18501t^2+b_i\). The script checks the following identities exactly, and checks the full returned coordinate map against the equation of \(E\).

| \(i\) | \(a_i\) | \(b_i\) | Squareclass \(m_i\) |
|---:|---:|---:|---:|
| 1 | 1764 | 48510 | −2310 |
| 2 | 1155 | 74088 | −2 |
| 3 | −462 | −185220 | 5 |
| 4 | 5292 | 16170 | −770 |
| 5 | 2310 | 37044 | −1 |

For the image \((X,Y)\) of any finite point with \(y\ne0\), the covering map has \(X+12334=(21t/y)^2\). In the split full 2-descent coordinates \(X-e_j\) for the three roots \(e_j\), the component at \(e_1=-12334\) therefore vanishes. The usual continuous extension at a root uses \(\prod_{k\ne j}(e_j-e_k)\). Thus all five localizations at good split primes lie in one line, the kernel of this component in the two-dimensional Kummer image. Swapping the two nonrational roots preserves the surviving bit because the product of the three components is a square. Equivalently the \(G_K\) images of all the covers lie in the same order-two subgroup of \(E[2]\) by the Kummer coordinate associated with \(T\).

The branch fibre of each covering map is its inverse image of \(O\), as is seen from the poles of \(X\) at all four distinct roots of \(f_i\). In fact \(f_i=a_i(t^2+9240/a_i)(t^2+9261/a_i)\). The two radicands have respective squareclasses \(m_i,110m_i\) in \(\mathbf Q^\times/\mathbf Q^{\times2}\). Over \(K\) the fibre splits after adjoining \(\sqrt{m_i}\). At a good odd split prime \(r\), the unique line coordinate is 0 or 1 according as \((m_i/r)=1\) or \(-1\). At each good nonsplit prime, exactly one of \(m_i,110m_i\) is a square mod \(r\), so the branch fibre has a local point, and all five classes localize to zero there. All primes dividing the leading coefficients, radicands, covering discriminants or denominators here are among \(2,3,5,7,11\).

## The auxiliary condition and density

Any two good primes detect at most two rational dimensions. To split off the three-dimensional rational group, fix the cutoff 1000 and use the first increasing split primes above it that successively increase the rational localization rank. This keeps every auxiliary outside the initial sample. The following rows give the one potentially nonzero local coordinate for every class.

| \(\ell\) | \(P,Q,T\) | \(s_1,s_2,s_3,s_4,s_5\) |
|---:|:---:|:---:|
| 1013 | 1,1,0 | 0,1,1,1,0 |
| 1033 | 0,1,0 | 0,0,1,0,0 |
| 1069 | 1,1,1 | 1,1,0,1,0 |

The rational rows have determinant one modulo 2. The rational subgroup thus maps isomorphically onto the full Selmer localization image, a three-dimensional subspace of the six-dimensional local target. The strict group \(C=\ker(\mathrm{Sel}_2\to\bigoplus_{\ell\in A} L_\ell)\) maps isomorphically to \(\Sha[2]\). A basis is \(c_1=s_2+s_4,\ c_2=s_5\). This uses three split auxiliaries and the full-image criterion in the project's [density reconstruction](../../../BSD_Parallel_Prompt_Pack/bsd_parallel_pack/DENSITY_REVIEW.md). The original two auxiliary lines cannot detect all rational classes on this curve.

Over \(K\) the two coordinates multiply their basis radicands, since they take values in the same order-two group. The resulting squareclasses are \(385,-1\). These are independent modulo the class of \(110\), giving \([F:K]=4\). For every eligible good split prime \(r\), Poitou–Tate comparing the structures relaxed at \(A\) and \(A\cup\{r\}\) identifies \((\operatorname{coker}\partial_r)^\vee\) with \(\mathrm{loc}_r C\). The usual self-dual Kummer local conditions are imposed at \(2\), the bad primes, and the real place in both structures. A zero obstruction occurs precisely at the primes splitting completely in \(F\). Chebotarev divided by the density of primes splitting in \(K\) gives \(1/[F:K]=1/4\). [Mazur–Rubin, global duality comparison (9.18)](https://arxiv.org/pdf/1503.04642#page=24)

## The first 50 eligible primes

The [per-prime CSV](localizations.csv) starts at 17 and ends at 487, traversing the first 50 good completely split primes without omissions. The 12 surjections occur at **61, 101, 157, 193, 233, 337, 349, 397, 401, 449, 457, 461**. The other 38 maps have rank one. All map ranks concern the whole relaxed group and follow by duality. The finite-prime calculation computes dual localization values of explicit global 2-Selmer classes. Actual spanning vectors in the primal relaxed group were not constructed. Local rows in the CSV are bitmasks in \(P,Q,T\) or \(s_1,\ldots,s_5\) order, with the first class in the least significant bit. The CSV gives the two-by-two **K** matrix on \(c_1,c_2\) and **MW_K** on \(P,Q\). Both use the rows \(X-e_1,X-e_2\) for the ordered cubic roots in the same CSV row. It also gives a basis of the annihilator in the dual singular coordinates, which is the image of the relaxed map by duality.

The Python run checks the Legendre symbols against direct Kummer coordinates of images of finite-field points on each of the five covers. The [independent finite-group check](finite_group_check.gp) enumerates all doubles in \(E(\mathbf F_r)\), evaluates the full covering maps and directly tests group membership. It selects split primes by factoring the cubic. All 250 class values, 50 rational rows and 50 map ranks agree across these paths, which share the PARI Selmer representatives, the fixed model, kernel and duality identity.

## Replay and scope

Run the following in this directory in PowerShell on the research machine.

~~~powershell
$gpExe = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
& $gpExe -fq descent.gp
& $gpExe -fq finite_group_check.gp | Set-Content -Encoding utf8NoBOM finite_group_replay.log
python -B localizations.py --compare-gp finite_group_replay.log
~~~

Certified outputs are [the descent transcript](descent.log), [finite-field transcript](finite_group_check.log) and [summary](summary.json). The calculations use exact rational, polynomial and finite-field inputs. The first 50 provide an empirical proportion of \(12/50\), while the limiting density is proved by the explicit field. These are fixed-curve, fixed-prime computations. No literature-priority claim has been established.
