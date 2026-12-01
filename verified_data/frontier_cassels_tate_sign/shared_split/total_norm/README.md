# Total norms for the two marked 2834 cycles

Write \(M=N_1N_2\) for the joint splitting field and \(K=M^{\langle\tau,\sigma\rangle}\). The exact scalar \(C=N_\sigma c_{xy}=N_\tau c_{yx}\) belongs to \(K\). The following calculation excludes a multiplicative family of 240 proposed total-norm generators, gives explicit norms for changing both cycle steps, and transfers the original norm equation to a degree-25 extension over a degree-12 base. An element of total norm \(C\) exists because \(c_{xy}\) is a relative norm; an explicit preimage remains outstanding. [Exact input](../../order4/reciprocity.json) · [Degree-12 target](../../order4/total.json)

## Finite obstruction for the proposed generators

The test uses thirty functions for each choice of first step \(1,2\), second step \(1,2\), and sign on the second edge. They include abscissa and ordinate sums and differences, the chord slope and intercept, coordinates and tangent expressions of a translated point, chords evaluated at the next edges, consecutive-edge chord and vertical evaluations, and translates involving the two root coordinates. Each column is computed by multiplying the actual 25 conjugates, then taking its fifth-power character. The exact functions and their order appear in the source. Single-field generators are covered by the stronger rectangle test below. [Functions and conjugates](norm.gp)

At 16 completely split primes with \(p\equiv1\bmod5\), every one of the 48 compatible embeddings reproduced \(C\) from both normalized orbit functions. At the 756 embeddings where all candidates are units, the character matrix over \(\mathbf F_5\) has rank 147. Adjoining the target column raises the rank to 148. Thus no integer powers of the 240 tested elements have total norm \(C\), even up to a fifth power. The archived dual witness annihilates every candidate column and pairs to one with the target. [Rank and dual witnesses](certificate.json) · [Matrix verification](analyze.py)

The same exclusion holds after allowing arbitrary multiplicative factors from each full normal closure \(N_1^\times,N_2^\times\). Take two ordered first-root embeddings with the same common quadratic image, and two compatible second embeddings. In the rectangle ratio, an arbitrary first-field factor cancels down the columns and an arbitrary second-field factor cancels across the rows. Both cancellations hold in \(\mathbf Q_p^\times\) even when an individual factor is a nonunit. At a completely split prime a remaining global fifth power gives a local fifth power. For \(p=240631\) the four target residues \(80086,148708,125150,201438\) have rectangle ratio 52611 with fifth residue 116662. This alone excludes either subfield product up to fifth powers. Applying the rectangles also to every geometric column gives rank 77, increasing to 78 after adjoining the target. [Residue rows at 240631](p240631.json) · [Combined obstruction](certificate.json)

An exact positive control is
\[
 C(A,B)C(A,-B)
 =N_{M/K}\!\left((x(A_0)-x(B_0))^{-1}\right).
\]
Indeed \(F_A(P)F_A(-P)=-\prod_i(x(P)-x(A_i))\) by its divisor and leading coefficient. The five evaluations at \(B_j\) and the 25 sign changes in reversing the abscissa differences cancel the two signs. All 768 embeddings passed this control.

## Explicit total norms for changing steps

Let \(A_i^{(s)}=R_{i+s}-R_i\) and \(B_j^{(t)}=S_{j+t}-S_j\). Let \(F_{A,s}\) have zeros \(-A_i^{(s)}\) and leading term \(+t^{-5}\) at \(O\). Put \(C_{s,t}=1/\prod_j F_{A,s}(B_j^{(t)})\). For a normalized Miller chord use \(m_{P,Q}(U)=-\ell_{P,Q}(U)/v_{P+Q}(U)\), where the coefficient of \(Y\) in \(\ell\) is \(+1\). It has divisor \([P]+[Q]-[P+Q]-[O]\) and leading term \(+t^{-1}\). Define
\[
 q_A^{(s)}(U)=\prod_{k=1}^{s-1}m_{-A_0^{(k)},-A_k^{(1)}}(U).
\]
Multiplication over the first five conjugates and cancellation of each intermediate orbit give the identity \(N_\tau q_A^{(s)}(U)=F_{A,1}(U)^s/F_{A,s}(U)\) for a variable \(U\) fixed by \(\tau\). Equality of leading coefficients fixes the constant. Applying this also to the reversed arguments and using the signed norm reciprocity gives
\[
 L_{s,t}
 =q_A^{(s)}(B_0^{(t)})\,
   q_B^{(t)}(A_0^{(1)})^s,\qquad
 N_{M/K}L_{s,t}=\frac{C_{s,t}}{C^{st}} .
\]

For the order-four action \(\alpha\) the paired steps are \((1,1),(3,2),(4,4),(2,3)\). Their products sum to 29. Let \(L_\#\) be the product of the four corresponding \(L_{s,t}\); put \(C_\#=\prod_{j=0}^3\alpha^j C\) and \(V=c_{xy}=1/F_{A,1}(B_0)\). Since \(N_{M/K}V=C^5\), one obtains the exact correction
\[
 N_{M/K}(L_\# V^6)=C_\# C.
\]
A witness \(\mu\in M^\alpha\) with \(\mathrm N_{M^\alpha/K^\alpha}\mu=C_\#\) gives the original total-norm witness \(L_\#V^6/\mu\). Conversely, a witness for \(C\) gives a fixed-field witness by norming under \(\alpha\). Here \(K^\alpha\) has degree 12 and \(M^\alpha\) degree 300. The two rational quintic root generators over \(K^\alpha\) give the latter field. The scalar \(C_\#\) had already been exported over this degree-12 field. The GP replay checked the 16 step identities separately at 48 compatible embeddings at each of 240631, 331031, 451201, totaling 2304 independent finite evaluations of the 25-factor norm. Each embedding also reproduces \(C_\#\) and the correction above. [Exact degree-12 coordinates](../../order4/total.json) · [All step checks](miller.json) · [Normalized chords](miller.gp)

An intermediate reduction uses the simultaneous reversal \(\iota\). It sends \(F_A(P)\) to \(-F_A(-P)\) and reverses the other orbit as well, so it sends \(C\) to \(-C\). In the common field the quartic conjugate of \(b\) is \(b'=(1+\sqrt{13})/2-b\). With \(\delta=b-b'\), the reduced target \(C/\delta^{25}\) is fixed. GP recovered it in 24 coordinates in the basis \((w+w')^j((w-w')\delta)^i\), \(0\le j<12,\ i=0,1\), where \(w'\) reverses the first five-cycle. Remultiplication by \(\delta^{25}\) recovered all 48 original coordinates. The fixed degrees are 600 over 24; if \(N_{M/K}\lambda=C\), then \(z=\mathrm N_{M/M^\iota}(\lambda/\delta)\) has fixed-field norm \((C/\delta^{25})^2\). Hence \(z^{13}/(C/\delta^{25})\) has that norm to its first power. Conversely a fixed-field norm witness times \(\delta\) works upstairs. [Intermediate field and scalar](degree24.json)

The per-prime transcripts store \([k,d,w,b,a_0,C,\text{character vector}]\). A \(-1\) inside the character vector denotes a zero reduction and that embedding is omitted from the relevant matrix. Reproduce the prime list and intermediate reduction with **python -B run.py primes** and **python -B run.py reduced**, then run **python -B run.py P** for each listed prime, **python -B analyze.py**, and **python -B miller.py**. Every GP invocation has a 70-second deadline. [Preregistered questions](plan.md)
