\\ 389a1 at the supersingular prime p = 107: signed L^+ / L^- coefficients from exact
\\ Mazur-Tate layers, every symbol by mseval (no Manin table, no C). Layers come from NLAYERS.
default(parisizemax, 8000000000);
read("signed_gp.gp");
E = ellinit([0,1,1,-2,0]); p = 107; K = 4;
check(ellglobalred(E)[1] == 389 && ellap(E,p) == 0, "setup");
[M, phi] = msfromell(E, 1);
check(denominator(phi) == 1 && mseval(M,phi,[oo,1/5]) == 2 && mseval(M,phi,[oo,0]) == 0, "repo symbol convention");
print("PARI ", version(), "; 389a1 [0,1,1,-2,0], p=", p, ", a_p=0; lambda(x)=mseval(msfromell(E,1),[oo,x]) (connected real period)");
NL = if(type(NLAYERS)=="t_VEC", NLAYERS, [1,2]);
{
for (t = 1, #NL,
  my(n = NL[t], w = getwalltime(), B, R, S);
  B = layerbins(M, phi, p, n);
  S = vector(K, k, sum(j = 0, #B-1, binomial(j, k-1) * B[j+1]));
  print("layer n=", n, " (denominator p^", n+1, ") wall_ms=", getwalltime()-w,
        " S_0=", S[1], " S_1 mod p^n=", S[2] % p^n, " S_2 mod p^n=", S[3] % p^n, " S_3 mod p^n=", S[4] % p^n);
  check(S[1] == 0, "S_0 must vanish (L(E,1)=0)");
  R = signed_from_bins(B, p, n, K);
  show(Str("layer n=", n), p, R);
  if (n >= 3, print("  bins_sha_like_checksum=", sum(j=1,#B, (j%1000003)*B[j]))));
}
quit
