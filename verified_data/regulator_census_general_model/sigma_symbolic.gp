\\ RC-1 symbolic check: sigma(t)/t for a general Weierstrass model.
\\ Solves the Mazur-Tate ODE  -(d/w)( (d sigma/w)/sigma ) = x(t) + c, sigma = t + O(t^2),
\\ with c = s2 = (b2 - e)/12 (PARI ellpadics2 convention), fixes the free t^2 coefficient by
\\ oddness sigma([-1]t) = -sigma(t), and compares with the closed form.
default(parisize,"400M");
T = varhigher("T");
n = 9;                        \\ series precision in T
a1='a1; a2='a2; a3='a3; a4='a4; a6='a6; e='e;
b2 = a1^2 + 4*a2;
c = (b2 - e)/12;
\\ formal group: w = T^3 + a1 T w + a2 T^2 w + a3 w^2 + a4 T w^2 + a6 w^3
w = T^3 + O(T^(n+4));
for(k=1,n+2, w = T^3 + a1*T*w + a2*T^2*w + a3*w^2 + a4*T*w^2 + a6*w^3);
x = T/w; y = -1/w;
om = deriv(x,T)/(2*y + a1*x + a3);          \\ omega = om dT
print("omega/dT = ", om + O(T^4));
D(f) = deriv(f,T)/om;
\\ unknown sigma = T(1 + s1 T + ... + sn T^n)
S = vector(n, k, eval(Str("'s",k)));
sig = T*(1 + sum(k=1,n,S[k]*T^k)) + O(T^(n+2));
res = -D(D(sig)/sig) - x - c;
\\ solve coefficient by coefficient (coefficient of T^(k-2) fixes s_k, k>=2)
sol = vector(n); sol[1] = S[1];
subsall(f) = for(k=2,n, if(sol[k]!=0, f = subst(f, variable(S[k]), sol[k]))); f;
{
for(k=2, n-1,
  r = subsall(res);
  co = polcoef(r, k-2, T);
  lin = polcoef(co, 1, variable(S[k])); cst = polcoef(co, 0, variable(S[k]));
  if(lin==0, error("no s_k at k=",k));
  sol[k] = -cst/lin;
);
}
print("ODE residual low coefficients (should be 0):");
r = subsall(res); for(k=-2, n-3, print("  T^",k,": ", simplify(polcoef(r,k,T))));
\\ oddness: inverse [-1]: t(-P) = x/(y + a1 x + a3)
it = x/(y + a1*x + a3);
sg = subsall(sig);
sgt(u) = subst(sg - O(T^(n+2)) + O(T^(n+2)), T, u);
odd = subst(truncate(sg), T, it) + sg;
c2 = polcoef(odd, 2, T);
s1v = -polcoef(c2,0,'s1)/polcoef(c2,1,'s1);
print("oddness forces s1 = ", s1v);
sgf = subst(sg, 's1, s1v);
oddchk = subst(subst(truncate(sg),'s1,s1v), T, it) + sgf;
print("oddness residual up to T^", n-2, ": ", vector(n-2,k,simplify(polcoef(oddchk,k,T))));
\\ closed form: sigma/t = 1 + (a1/2)t + (8(a1^2+a2)+e)/24 t^2 + ((a1^3+2a1a2+2a3)/4 + a1 e/16) t^3 + O(t^4)
cf = [a1/2, (8*(a1^2+a2)+e)/24, (a1^3+2*a1*a2+2*a3)/4 + a1*e/16];
got = vector(4, k, simplify(polcoef(sgf, k+1, T)));
print("sigma/t coefficients t^1..t^4:");
for(k=1,4, print("  t^",k,": ", got[k]));
print("closed form t^1..t^3 match: ", vector(3,k, simplify(got[k]-cf[k])==0));
\\ z-form check: sigma(z) = z + (e/24) z^3 + O(z^5)   (z = formal log)
z = intformal(om, T);
print("formal log z = ", z + O(T^5));
zf = z + (e/24)*z^3;
print("sigma - (z + e z^3/24) = ", simplify(sgf - zf + O(T^5)));
\\ completed-square parameter t' = -x/Y, Y = y + (a1 x + a3)/2 : expect even, 1 + (2 b2 + e)/24 t'^2 + O(t'^4)
tp = -x/(y + (a1*x + a3)/2);
\\ invert tp(T) to get T(tp)
Tinv = serreverse(tp + O(T^(n)));
U = variable(Tinv);
sp = subst(truncate(sgf), T, Tinv) / T;   \\ sigma(t(tprime))/tprime
print("sigma/t' in t' (completed model): ", simplify(sp + O(T^5)));
print("expected t'^2 coeff (2 b2 + e)/24: ", simplify(polcoef(sp,2,T) - (2*b2+e)/24)==0);
\\ log(sigma/t), the quantity a census kernel evaluates
lg = log(sgf/T);
lcf = [a1/2, (5*a1^2 + 8*a2 + e)/24, a1^3/8 + a1*a2/3 + a3/2 + a1*e/24];
print("log(sigma/t) coefficients t^1..t^3: ", vector(3,k,simplify(polcoef(lg,k,T))));
print("closed form log(sigma/t) match: ", vector(3,k, simplify(polcoef(lg,k,T)-lcf[k])==0));
\\ 389a1 specialization
s389 = substvec(lg + O(T^4), ['a1,'a2,'a3,'a4,'a6], [0,1,1,-2,0]);
print("389a1: log(sigma/t) = ", s389, "   sigma/t = ", substvec(sgf/T + O(T^4), ['a1,'a2,'a3,'a4,'a6], [0,1,1,-2,0]));
quit;
