# Reversed 2834d1 norm equation

The reciprocal-chord scalar for row 5 first and row 11 second gives an exact degree-200 over degree-40 norm equation. The reduced base polynomial has coefficients of at most 11 digits. Its 40-degree target is given explicitly in the same power basis. The field norm from degree 40 to the natural degree-20 subfield already has an explicit preimage. A degree-200 preimage and the signed Cassels–Tate digit remain open. [Reduced polynomial and target](small.json) · [PARI definitions](pari_input.py)

## Fields, orientation and transfer

Let b generate the cyclic quartic of the row-5 Frobenius splitting field, a the displayed quintic root, and σ the positive generator on a in the archived coordinates. For i in Z/5 put Aᵢ = R(σⁱ⁺¹a)−R(σⁱa). Let u,v be distinct ordered roots of the row-11 quintic and put T=R(v)−R(u). The two signed model classes are row 5 = −(2,4) and row 11 = −(1,4). Their ordered determinant is −1, so the row-5-first rational pairing is the negative of the original marked rational pairing. For an ensuing invariant sum on the prime-to-five common field of degree 48, recovery of the original rational digit also multiplies by 48⁻¹ mod 5. The combined factor is −2 mod 5. [Signed marks](../models196/signed-2834.txt) · [Quintic points and σ](../cyclic_fields/2834-points.json) · [Row-11 difference](../cyclic_fields/2834-first-chord.json)

Use the archived function G with zeros at Aᵢ and coefficient +1 at XY. Then F(P)=G(−P) has zeros −Aᵢ, coefficient −1 at XY and leading term +t⁻⁵ for t=−X/Y. The reversed scalar c=1/F(T) equals the ordered product of reciprocal chords. Its coefficient field is L=Q(b,u,v) of degree 80. The row-5 quartic and the degree-20 ordered-pair field are linearly disjoint. The only possible common nontrivial quotient of the two normal closures is the sign quadratic, which the ordered-pair S₃ stabilizer does not fix. Over L adjoining a gives the cyclic degree-five field M. [Quartic orbit function](../cyclic_fields/2834-cocycle.json) · [Exact coefficients and scalar](tower.json)

Let B be the order-two conjugate of b, and let ι fix a, interchange u,v and send b to B. The reflection fixing a reverses the row-5 five-cycle and the swap negates T. The product defining c changes sign. Set Δ=v−u and d=c/Δ⁵. Exact tower arithmetic verifies ι(d)=d. Then L₀=L^ι has degree 40 and M₀=M^ι=L₀(a) has degree 200. Thus a norm solution N_{M₀/L₀}(λ₀)=d gives N_{M/L}(Δλ₀)=c. Conversely a solution of the latter equation, divided by Δ, has norm d. Multiplying by its ι-conjugate gives an element of M₀ of norm d². Cubing that element and dividing by d gives a norm preimage of d. This proves equivalence. The non-Galois extension M₀/L₀ uses PARI flag 0. [Exact involution and field computation](reverse.gp)

The integral generator θ=bu+Bv satisfies the exported monic irreducible degree-40 polynomial. Exact rational linear algebra in the 80-dimensional tower recovers the numerator Q with d=Q(θ)/(D P′(θ)). The PARI-reduced presentation independently checks the root map and transformed target. At each prime 10529, 39439, 47869 every one of the 80 embeddings passes two nondegenerate translated reciprocal-chord evaluations. The primitive generator takes 40 distinct values at each prime. A distinct computation certified the maximal order, proved that d itself has degree 40, and partially factored its rational norm. [Original absolute model](absolute.json) · [480 chord evaluations](controls.json) · [Field checks](field-check.json)

## Explicit norm down to degree 20

Write H=Q(√13, {u,v}) for the compositum of the sign quadratic and the unordered-pair field. The latter has group stabilizer S₂×S₃ and degree 10. Let s interchange only u,v on L₀; its fixed field is H. On the 80-dimensional field one realizes s by also changing the order of the three unused row-11 roots if necessary, so that the lift agrees on the common sign quadratic. Extend s to M₀ fixing a. The central edge A₂ = R(σ³a)−R(σ²a) changes to its negative under row-5 reflection fixing a. Hence x(A₂) lies in H(a). Define

    n = 1 / (Δ² (x(T) − x(A₂))).

Let h(X)=∏ᵢ(X−x(Aᵢ)). Its coefficients lie in Q(√13). Using the Weierstrass equation, exact polynomial arithmetic gives F(P)F(−P)=−h(x(P)). Therefore

    N_{H(a)/H}(n) = 1/(Δ¹⁰ h(x(T))) = d·s(d),
    d/s(d) = −F(−T)/F(T).

The same n embedded in M₀ has norm d·s(d) over L₀. It suffices to find any v₀∈M₀ with N_{M₀/L₀}(v₀) in d H×. Then (n v₀/s(v₀))³/d has norm d. Conversely an actual norm preimage satisfies the weakened condition with multiplier one. The equality of the norm down to H alone leaves this latter condition open. [Central edge, orbit polynomial and both components](down.json) · [Verification](down.py)

Dividing d by the norm of n gives 1/s(d), whose absolute logarithmic Weil height equals h(d). Both are 11.85385268. The norm-one target d²/N(n)=d/s(d) has height 11.06674911, and the explicitly norm-equivalent target d·N(Δ²)=dΔ¹⁰ has height 11.75266261. The measurements use the primitive minimal polynomials of degree 40, their leading coefficients, and the conjugates computed at 200 decimal digits. [Height measurements](heights.json)

A bounded search tested x(T±mA), differences of such coordinates and central-edge coordinates, and sums or slopes of completed-square ordinates divided by Δ or b−B, with small integral and barycentric shifts. The two reflection-odd edges join vertices 2,3 and 1,4, and m is one or two. All 264 factors were evaluable at four embeddings of each of 10529 and 39439. Their norm phases, their reciprocals and the identity gave 265 distinct signatures. No product of at most four factors had phase d/s(d), after comparing 35,050 distinct pair signatures with the target complements. [Finite factor definitions](reverse.gp) · [Short-product search](phase.py) · [Results](phase-check.json)

The common degree-1200 extension is locally cyclic over the degree-48 base. Its only ramified decomposition groups are the two inertia lines above 2. [Local decomposition and idelic consequences](local-decomposition.md)

## Replay

Run the following from the repository root. Each GP worker has a watchdog of at most 70 seconds. The generic 256 MB solver probe loaded the small field and timed out during initialization after 60 seconds. [Probe result](probe.json) · [Official PARI documentation for relative norms](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#rnfisnorminit)

~~~powershell
$dir='verified_data/frontier_cassels_tate_sign/reverse2834'
foreach ($name in 'run','small','field_check','down','heights','phase','probe') { python -B "$dir/$name.py" }
python -B "$dir/pari_input.py"
~~~
