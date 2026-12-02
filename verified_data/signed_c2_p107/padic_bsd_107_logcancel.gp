/* Where log_p(1+p)^2 enters the p-adic BSD check of padic_bsd_107.gp, and how it cancels.
   Our coefficients c2^pm are T-coefficients, T = (1+p)^s - 1. PARI's ellpadicbsd formula uses the
   s-derivative, and ellpadicregulator uses unnormalized log_p heights. Chain rule: dT/ds at s = 0
   is h = log_p(1+p), so L(s) = c2 h^2 s^2 + O(s^3) and L''(0)/2! = h^2 c2: the factor U = 2 h^2 V.
   Dividing the identity by h^2 gives the h-free form
       (1 - F/p)^(-2) * (c2^+/p, -c2^-/p) * tors^2/Tam = 2 * Reg_p / h^2  ( = 2 * Reg_gamma ),
   i.e. the T-coefficients pair with the gamma-normalized regulator Reg_gamma = Reg_p / log_p(gamma)^r
   of Mazur-Tate-Teitelbaum. The 2 is the connected/full real-period factor (389a1: two components). */
p = 107; E = ellinit([0,1,1,-2,0]);
h = log(1 + p + O(p^12));
V = [21 + O(p), 76 + O(p)]~; V = [V[1]/p, -V[2]/p]~;
F = [0,-p;1,ellap(E,p)];
A = (matid(2) - F/p)^(-2) * V * elltors(E)[1]^2 / ellglobalred(E)[3];
R = ellpadicregulator(E, p, 10, [[0,0],[1,0]]);
B = 2 * R / h^2;
print("v_p(h) = ", valuation(h, p), "   v_p(h^2) = ", valuation(h^2, p));
print("h-free Manin side (1-F/p)^-2 V          = ", A~);
print("2 Reg_p / h^2  (= 2 Reg_gamma)          = ", B);
print("difference (zero to input precision)    = ", A~ - B, "  ", A~ - B == 0);
print("same check with h^2 kept (padic_bsd_107): ", (matid(2) - F/p)^(-2) * (2*h^2*V) / 2! - 2*R~ == 0);
quit
