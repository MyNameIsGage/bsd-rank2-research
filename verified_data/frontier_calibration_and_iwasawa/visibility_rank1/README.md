# A Mordell–Weil and Sha basis for 196794.bf1 at 5

For the ordered basis below, the full-real-period Kurihara digit divided by the weighted localization determinant is **4 modulo 5** at the three primes 11, 31 and 131. The denominator uses a specified Weil multiplier and the actual Mordell–Weil generator. The Cassels–Tate value on the two quotient generators is still needed for a symplectically normalized comparison.

## Global classes and local Selmer conditions

The minimal models of E (Cremona 196794cd1, LMFDB 196794.bf1) and F (Cremona 196794bj1) are [1,-1,0,-672055191,-6705708066275] and [1,-1,0,234,256]. Fisher identifies F as the visibility partner and gives twelve explicit quintic models up to sign. They represent a two-dimensional subspace of Sel₅(E) disjoint from E(ℚ)/5. The ordered rational generators on F are P₁=(2,26), P₂=(-1,5), P₃=(29,161). The generator on E is R=(-14967,7490). [Fisher's table](https://www.dpmms.cam.ac.uk/~taf1000/g1data/sha5eqns.150000-199999) · [Table conventions](https://www.dpmms.cam.ac.uk/~taf1000/g1data/order5.html) · [Cremona's generators](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.190000-199999)

The newform coefficients agree modulo 5 at all 73,080 indices through the weight-two Sturm bound, including indices divisible by a bad prime. Sturm's theorem gives congruence at every index. At 7 the common residual Frobenius characteristic polynomial has discriminant −27 ≡ 3 modulo 5, so both two-dimensional residual representations are irreducible over the base field. Equality of Frobenius characteristic polynomials and Brauer–Nesbitt give a global Galois isomorphism φ from F[5] to E[5]. Both modules contain a nontrivial transvection in their Galois image by multiplicative reduction at 13 and the discriminant valuations below. Their Galois endomorphism fields are therefore the scalars. A quadratic endomorphism field would make Galois linear in dimension one over that field and preclude a nontrivial unipotent element. [Sturm bound](https://www.lmfdb.org/knowledge/show/cmf.sturm_bound) · [Computation](receipt.txt)

At 13 the minimal discriminants have exponents 1 for F and 2 for E. Their ratio is a nonsquare modulo 5. The multiplicative symplectic criterion gives a nonsquare Weil multiplier. Multiplying φ by a scalar allows us to prescribe its multiplier d=2, leaving precisely a sign. [Freitas–Kraus, Theorem 13](https://doi.org/10.1090/memo/1361)

At 2, 3, 13 and 29 respectively the local Tamagawa factors are 1, 2, 2, 1 for E and 2, 4, 1, 1 for F. Both curves have good reduction at 5. Česnavičius's Theorem 1.1 identifies their 5-Selmer conditions under φ. Away from 5, the Kummer condition is unramified when the local Tamagawa factor is prime to 5. At 5, the finite-flat condition is determined by the generic fiber since the ramification index 1 is less than 4. The real cohomology vanishes at odd order. All three transported Kummer classes Vᵢ = φ₍∗₎δ(Pᵢ) are therefore global Selmer classes. Their simultaneous localization is invertible in the witness below. They exhaust Sel₅(E) by Kim's Theorem 1.10, the three-prime unit and the three independent classes. Indeed, applying the theorem at a minimal unit forces its length to equal the residual Selmer dimension. The residual representation is surjective by irreducibility, a transvection and the surjective cyclotomic determinant. The curve is nonanomalous and its optimal Manin constant is a unit at 5. [Česnavičius, Theorem 1.1 and §1.10](https://www.imo.universite-paris-saclay.fr/~kestutis.cesnavicius/selmer-flat.pdf#page=2) · [Kim, Theorem 1.10 and §8(4)](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=8) · [Triple computation](../rank1/fourier.json)

## Finite-field localization

For either curve C at an auxiliary prime ℓ, write N for the size of C over the residue field. Let H generate the cyclic 5-primary quotient, and write v(X) for the coordinate of X modulo 5. The weight b is the discrete logarithm of the reduced Tate pairing of ([N/5]H,H), to the base g^((ℓ−1)/5) for the least primitive root g. PARI's unreduced output is raised to (ℓ−1)/5 in every case. The product b v(X)² is independent of the choice of H.

Write D for arithmetic Frobenius. A Kummer class of X is represented by x=(D−1)Y with 5Y=X. Cayley–Hamilton gives (aℓ−1−D)(D−1)=N, hence [N/5]X=(aℓ−1−D)x. The reduced Tate pairing is given by the Weil pairing of this torsion point with the Kummer Frobenius value, with the order convention fixed on both curves. Inverting both pairings preserves the transport law. The two operators aℓ−1−D correspond modulo 5, and applying φ multiplies each pairing logarithm by d. The quadratic form on E, pulled back along φ, thus equals d times the form on F. The weighted determinant on V₁,V₂,V₃ is d³ times the weighted determinant on the ordered rational generators of F.

| ℓ | Least primitive root | Local coordinates of P₁, P₂, P₃ on F | b |
|---:|---:|---|---:|
| 11 | 2 | 1, 3, 1 | 2 |
| 31 | 3 | 2, 1, 1 | 1 |
| 131 | 2 | 2, 2, 3 | 3 |

The row determinant and the product of the exponents both equal 1 modulo 5. The weighted determinant on the transported basis is 2³ ≡ 3, and the independent full-period digit for E is 44452 ≡ 2. Their quotient is 4. The other nonsquare choice d=3 gives quotient 1 on the transported generators.

## Identifying the Mordell–Weil line

The coordinates c of δ(R) in the transported basis must satisfy the following equation at every admissible prime.

    b_E v_E(R)² = 2 b_F (v_F · c)²  (mod 5).

Among 124 nonzero vectors c, the primes 11, 31, 131, 181 and 241 successively reduce the counts to 50, 20, 8, 4 and 2. The survivors ±(2,1,1) pass all ten admissible primes through 1000 and all twelve additional primes in the interval 1001–3000. Existence of the global pullback and exhaustive elimination at the first five primes identify it up to sign. Choose the sign of φ so that 2V₁+V₂+V₃=δ(R).

Consequently δ(R),V₁,V₂ is an actual basis whose last two vectors project to a Sha basis. Its change-of-basis determinant is 1. The finite 5-primary Sha is (ℤ/5)² by Kim's §8(4) structure computation, with the problematic printed triple using 13 replaced here by a verified triple using 31. Let the Cassels–Tate value on the images of V₁,V₂ be t/5 modulo ℤ with t nonzero modulo 5. Replacing V₂ by V₂/t scales the weighted determinant by t⁻². **The full-period ratio on the CT-normalized basis is 4t² ∈ {1,4}.** Fisher supplies no value of t on this ordered pair of generators, and t was not evaluated here.

The additional proposed trial prime 41 gives group orders 51 on F and 36 on E, so it fails the admissibility test. The verified witness uses 31.

Run python replay.py in this directory. Its optional first argument or the environment variable BSD_GP can point to PARI/GP. The 75-second timeout covers the complete calculation. [PARI 2.19.1 output](receipt.txt)
