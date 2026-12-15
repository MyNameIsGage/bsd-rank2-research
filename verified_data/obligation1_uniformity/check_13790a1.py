# Test of Destrempes-Malinin (arXiv 1703.02215v2) Theorem 5 at l = 11 on 13790a1 = LMFDB 13790.c1.
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(60)
E = pari('ellinit([1,1,0,-5273441733,-147399479888563])')
gr = pari.ellglobalred(E)
N = gr[0]
print("conductor", N, pari.factor(N))
print("Tamagawa product", gr[2])
print("torsion", pari.elltors(E)[0])
D = E[11]  # discriminant (member .disc is index 12 -> 0-based 11)
print("disc factored", pari.factor(D))
c4, c6 = E[9], E[10]
A, B = -27*c4, -54*c6
Dp = 4*A**3 + 27*B**2
print("short model A,B integral; 4A^3+27B^2 = -2^2*3^9*1728*disc ?", Dp == -78732*1728*D)
print("11 | 4A^3+27B^2 ?", Dp % 11 == 0)
print("a_11 =", pari.ellap(E, 11), " (ordinary iff a_11 mod 11 != 0)")
print("analytic rank, L^(r)(1) =", pari.ellanalyticrank(E))
# analytic order of Sha in rank 0: L(E,1) * tors^2 / (Omega_full * Tam)
L1 = pari.lfun(pari.lfuncreate(E), 1)
c = pari.ellbsd(E)  # BSD constant: L^(r)(1)/r! = c * Reg * #Sha


sha_an = L1 / c
print("analytic Sha = L(E,1)/ellbsd(E) =", sha_an)
print("isogeny matrix (degrees):", pari.ellisomat(E)[1] if pari.ellisomat(E) else "none")
# LMFDB short model y^2 = x^3 + A x + B (the model form used in Destrempes-Malinin Thm 5)
A2, B2 = pari('-6834380486643'), pari('-6876967617973499058')
E2 = pari.ellinit([A2, B2])
print("LMFDB short model isomorphic to minimal model:", bool(pari.ellisisom(E, E2) != 0))
Dp2 = 4*A2**3 + 27*B2**2
print("LMFDB short model: 4A^3+27B^2 factored:", pari.factor(Dp2), " 11 divides?", Dp2 % 11 == 0)
print("ord_q(Delta_min) for q | N:", [(q, pari.valuation(D, q)) for q in [2,5,7,197]], "(none divisible by 11 => mod-11 rep ramified at each q || N)")
