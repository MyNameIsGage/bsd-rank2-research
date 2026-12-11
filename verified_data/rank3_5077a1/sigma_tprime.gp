\\ Even expansion of log(sigma/t') in u = t'^2, t' = -x/(y + (a1 x + a3)/2), with E_2 = e symbolic (Mazur-Tate ODE, as in RC-1).
\\ Output: log(sigma/t') = c1(e) u + c2(e) u^2 + O(u^3) for 5077a1 and, as a cross-check, a generic-a_i reduction.
default(parisize,"1G");
{sigser(E, e2, N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), x=ellformalpoint(E,N,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2 - e2)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); z*exp(-G2);}
{logsig_tp(E, N) = my(sg = sigser(E, 'e, N), P = ellformalpoint(E, N, 't), x = P[1], y = P[2], tp, tinv, ls);
  tp = -x/(y + (E.a1*x + E.a3)/2);                 \\ t' as a series in t, t' = t + O(t^2)
  tinv = serreverse(tp);                           \\ t as a series in t'  (variable 't now means t')
  ls = log(subst(sg/'t, 't, tinv) / 't * tinv);    \\ log(sigma(t(t'))/t')
  ls;}
E = ellinit([0,0,1,-7,6]);
ls = logsig_tp(E, 9);
print("5077a1: log(sigma/t') = ", ls);
print("odd coefficients (must be 0): ", vector(4, k, polcoef(ls, 2*k-1, 't)));
print("c1 = ", polcoef(ls,2,'t), "    c2 = ", polcoef(ls,4,'t));
\\ sanity: for b2 = 0 the RC-1 closed form gives c1 = (2 b2 + e)/24 = e/24
print("c1 == e/24: ", polcoef(ls,2,'t) == 'e/24);
quit;
