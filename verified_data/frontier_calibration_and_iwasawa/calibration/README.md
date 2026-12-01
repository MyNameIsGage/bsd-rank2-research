# Absolute scalars in specified visible bases

For 2834d1 at 5 the full-period calibration in the ordered basis obtained from Fisher's visibility construction is **1**. Its visible partner 2834c1 has scalar **4** in the ordered rational basis given by Fisher. Across fourteen primes there are 65 transverse and 26 deficient pairs. Their weighted determinants reproduce all 91 digits. The 15 signed integers that were previously available agree exactly and 76 pairs extend that sample. [All integer pairs](pairs.json)

## How the basis was fixed

Take \(E=[1,-1,1,-8109,-279017]\) and \(F=[1,0,0,-607,5721]\), the indirectly 5-congruent curves of Fisher's Example 6.7. On \(F\) take \(P=(-10,109)\), \(Q=(-28,45)\). The rank intervals from GP are \([0,0]\) and \([2,2]\); both have trivial torsion and one real component. Their Tamagawa products are 1 and 24. Fisher identifies the visible classes from the congruence with elements of \(\Sha(E)[5]\); since \(E(\mathbf Q)/5=0\), their Selmer lifts are unique. Equivalently, both representations have matching local finite-flat conditions at 5 and unramified conditions away from 5 under the prime-to-5 Tamagawa hypotheses. The determinant at 71 and 211 certifies independence, and the earlier Selmer dimension calculation proves that this is the whole basis. [Fisher, Example 6.7](https://www.dpmms.cam.ac.uk/~taf1000/papers/invenqI.pdf#page=20) · [Česnavičius, Theorem 1.1](https://www.imo.universite-paris-saclay.fr/~kestutis.cesnavicius/selmer-flat.pdf) · [Prior analytic and Selmer calculation](../../../synthesis/preprint_claude_audit.md)

At each prime our local generator is the first finite point in \((x,y)\) order for which multiplication by \(\#F(\mathbf F_\ell)/5\) is nonzero. The local weight is the log of the reduced Tate pairing, always raising the unreduced PARI value to \((\ell-1)/5\). A congruence \(\phi:F[5]\to E[5]\) with Weil multiplier \(d\) commutes with Frobenius and \(a_\ell-1-\mathrm{Fr}\) on the residue representation. If \(5Z=H\) then \((a_\ell-1-\mathrm{Fr})(\mathrm{Fr}-1)Z=[\#F(\mathbf F_\ell)/5]H\). Thus transport multiplies the quadratic local pairing by \(d\). For \(k\) simultaneous rows it multiplies the weighted determinant by \(d^k\). Here \(d\) is nonsquare and \(d^2=4\) for both choices. This computes the denominator on \(E\) without fitting any analytic digit or identifying the two finite groups with each other. [Local coordinates](visibility.json)

The first two rows on \(F\) are \((1,4),(2,1)\), with weights 3 and 4. Their determinant is 3 modulo 5. Thus \(D_F=3,\ D_E=2\). The signed full-period sum on \(E\) at that pair is \(-2048\equiv2\). A change to the dual basis of those two localizations would give a different scalar. The CT value on the visible pair is a separate datum. [Data and sign comparison](pairs.json) · [Volume formula and open identification](../theory/volume.md)

## An exact congruence at every conductor

Both curves have level \(2\cdot13\cdot109\). The PARI plus-symbol maps were evaluated on all \(3\cdot14\cdot110=4620\) projective classes \((c:d)\) attached to unimodular oriented Manin symbols. For each local projective index choose \((x,1)\) or \((1,0)\), use CRT, lift to a coprime integral bottom row, then complete to determinant one by Bézout. Multiply the connected-period symbol by two to obtain an integer. Here both curves have one real component. The two entire edge lists are congruent modulo 5 with multiplier \(s=1\), uniquely. Since these symbols generate all cusp paths, the full-period modular integrals, and hence all their like-normalized modular-symbol sums, are congruent at every support. A congruence of \(q\)-expansion coefficients by itself would leave the two period normalizations undetermined. [E cochain](cochain.json) · [F cochain](visible_cochain.json)

The direct calculation takes the Euclidean convergents of \(a/n\) and indexes the corresponding oriented bottom rows. The sign alternates to keep each representative in \(\mathrm{SL}_2\). The 16 scalar path controls across the two curves come directly from PARI. A paired unit contributes twice its plus symbol times the product of the nonnegative discrete log representatives. Eight twenty-fifths of all units contribute after quotienting by sign. These data verify \(\kappa_E=s\,d^{-2}\kappa_F=1\) in the specified bases. The complete-symbol congruence and the naturality of the local comparison prove the transport law itself for every transverse pair where the two calibrations are defined. [Paired evaluator](pairs.py)

## Other normalization controls

The odd-rank sign was tested at 5, 7, 11 and 13 on 37a1 and 43a1 with the point \((0,0)\). The procedure uses the first eligible prime with nonzero rational image and positive logs. All eight full-period ratios are \(-1\). At 7 on 43a1 the reduction is supersingular, so this row is a sign test only. On the rank-zero optimal curves 11a1 and 15a1 the empty determinant is 1. Their full symbols are \(1/5\) and \(1/8\), exactly \(5/5^2\) and \(8/8^2\). The connected symbol on 15a1 is \(1/4\), verifying the factor \(c_\infty=2\) independently of the torsion denominator. [37a1](odd-controls.json) · [43a1](odd-43.json) · [Rank-zero controls](zero-controls.json)

## Reproduction

From this directory run the commands below with a local GP executable in the BSD_GP environment variable. Python's standard library suffices for the offline arithmetic check. NumPy and Numba are needed to regenerate the 91 paired sums. Each GP subprocess has an 80-second limit. Set the executable with the --gp option when necessary. The lattice calculation reads the same local-weight routine and recomputes integral quotient coordinates before reduction.

~~~text
python -B run_gp.py cochain
python -B run_gp.py visible_cochain
python -B run_gp.py visibility
python -B run_gp.py 389a1 --places 41 61
python -B run_gp.py 1141a1 --places 71 311
python -B run_gp.py 196794cd1 --places 11 31 131
python -B run_gp.py 53295337.a1 --q 3 --places 13 31 37 43
python -B run_gp.py controls
python -B pairs.py
python -B lattice.py
python -B verify.py
~~~
