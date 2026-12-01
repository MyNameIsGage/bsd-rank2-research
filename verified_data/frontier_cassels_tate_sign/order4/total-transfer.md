# A degree-25 norm over a degree-12 field

Put \(K_0=K^{\langle\alpha\rangle}\), \(M_0=M^{\langle\alpha\rangle}\) for the simultaneous order-four automorphism of the [forward construction](README.md). In the explicit [degree-12 power basis](total.json) let \(S=\prod_{j=0}^3\alpha^j C\). The field \(M_0=K_0(r_0,a_0)\) has degree 25 over \(K_0\); the restrictions of the 25 elements in \(G=\langle\tau,\sigma\rangle\) are its embeddings. The two root fields generate a degree-25 field over \(\mathbf Q\), checked by exact composition. Its integral defining polynomial remains irreducible over \(K_0\), since 12 and 25 are coprime. This gives an ordinary norm equation with absolute degrees **300 over 12**. GP verified \(S\) by descending the four conjugates from \(K\) and independently norming the earlier degree-60 scalar to \(K_0\). The target has degree exactly 12.

Two signed comparisons explain why solving this smaller equation suffices.

1. For each power of \(\alpha\) use the corresponding edges of steps \(b_j=1,3,4,2\) and \(d_j=1,2,4,3\) on the two torsors. With respect to the original \(\tau,\sigma\) generators, these edges represent \(b_jx,d_jy\) because \(R_{i+b}-R_i\) is the sum of \(b\) successive edges. Multiply the four geometric three-cochains and their four moved-divisor corrections. The common total scalar for this product is \(S\). The signed local sum for the four moved correspondences over \(K\) computes \(-\sum b_jd_j\langle x,y\rangle_K=-29\langle x,y\rangle_K\). Multiplication by \((-29\cdot48)^{-1}=2\bmod5\) recovers the original rational digit from that particular sum. The local two-cocycle terms, as well as the primitives, must be combined. [Geometric correction](geometric-cochain.md)
2. Normalized Miller chords also transfer a preimage back to the **single original** scalar \(C\). The products \(L_{s,t}\) in the [Miller calculation](../shared_split/total_norm/README.md) have norm \(C_{s,t}/C^{st}\), with \(C_{s,t}\) the step-\((s,t)\) common scalar. Put \(L_*=\prod_j L_{b_j,d_j}\). Then \(N_G L_*=S/C^{29}\) and \(N_G c_x=C^5\). Thus if \(N_{M_0/K_0}\mu=S\), the element \(L_*c_x^6/\mu\) has total norm \(C\). Conversely the product of the four conjugates of any original total norm witness belongs to \(M_0\) and has norm \(S\). Both orders of transfer can be checked directly, and the 16 step-pair identities were tested at 48 embeddings at each of three primes. [Miller test values](../shared_split/total_norm/miller.json)

## An equation over degree six

Let \(\rho\) send \(r_i\) to \(r_{-i}\) and fix the row-5 roots. This even permutation is compatible with the common quadratic subfield and commutes with \(\alpha\). Write \(H=K_0^\rho\), \(U=M_0^\rho\), of degrees 6 and 150. Both base fields and the rational relative degree-25 polynomial are given in the [exact input](total.json). The generator of \(H\) is \(h_0+\rho h_0\) with \(h_0=\sum\alpha^j(wb)\). GP verified its degree, reconstructed the trace and norm of \(S\) over \(H\), and exported \((S-\rho S)^2\).

The central first edge \(A_2=R_3-R_2\) changes sign under \(\rho\). Thus \(n=1/(x(B_0)-x(A_2))\) is fixed by \(\rho\). Reversing the first cycle takes \(F_X(P)\) to \(-F_X(-P)\). Using \(F_X(P)F_X(-P)=\prod_i(x(A_i)-x(P))\) and the odd number 25 of pairs gives
\[
 C\,\rho C=N_G n,\qquad
 S\,\rho S=N_{M_0/K_0} n_*,\quad n_*=\prod_{j=0}^3\alpha^j n\in U .
\]
Put \(\xi=S-\rho S\). Then \(K_0=H(\xi)\) and \(M_0=U(\xi)\). It suffices to find \(z\in U\) with
\[
 \frac{N_{M_0/K_0}(z+\xi)}S\in H^\times .
\]
For such \(z\), set \(v=z+\xi\) and \(\mu=(n_*v/\rho v)^{13}/S\). Its norm is \(S^{26}/S^{25}=S\). Conversely, write any preimage as \(v_0+v_1\xi\) over \(U\). If \(v_1=0\), its norm would lie in \(H\), whereas \(S\) has degree 12. Dividing by \(v_1\) gives the displayed condition for \(z=v_0/v_1\). Using the degree-25 polynomial from the input, a single resultant computes this equation in 25 coefficients over \(H\). This is a scalar condition with an unknown element of \(H^\times\). The ordinary norm remains the degree-25 equation over \(K_0\). The independent controls compute the central-edge norm and recover \(S\) at three completely split primes; these local constructions do not give a global \(z\). [Local checks](moved.json)

PARI computed the maximal order of the degree-12 base, of discriminant \(849447807911871470848\). Its generic relative norm initializer reached the 65-second limit on the degree-25 equation. [Solver transcript](total-attempt.txt)

Use the environment variable BSD_GP or a GP executable on PATH. In this directory run the following commands after the [earlier replay](README.md).

~~~powershell
python -B total.py
python -B moved.py
python -B total_attempt.py
~~~
