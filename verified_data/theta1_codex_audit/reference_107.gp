\\ Direct exact reference for 389a1, independent of the Manin-symbol kernel.
\\ delta = t^p mod p^2 is the unique (p-1)-st root lifting t.
\\ In each delta-coset walk by gamma = 1+p to sort every unit into a bin.
{
  my(p = 107, q = p^2, gamma = 1+p, E = ellinit([0,1,1,-2,0]));
  my(ms = msfromell(E,1), bins = vector(p), used = vector(q));
  if (ellglobalred(E)[1] != 389 || ellap(E,p) != 0, error("wrong curve or prime"));
  for(t = 1, p-1,
    my(delta = lift(Mod(t,q)^p), a = delta);
    if (delta % p != t || Mod(delta,q)^(p-1) != 1, error("Teichmuller lift"));
    for(j = 0, p-1,
      if (used[a+1], error("duplicate unit"));
      used[a+1] = 1;
      bins[j+1] += mseval(ms[1],ms[2],[oo,a/q]);
      a = (gamma*a) % q
    );
    if (a != delta, error("coset failed to close"))
  );
  if (vecsum(used) != p*(p-1), error("unit coverage"));
  my(S = vector(3, k, sum(j=0,p-1,binomial(j,k-1)*bins[j+1])));
  my(c = lift(Mod(-S[3],p)));
  print("p=",p);
  print("units=",vecsum(used));
  print("connected_bins=",bins);
  print("theta_connected_moments=",S);
  print("c2_plus_connected_mod_p=",c);
  print("c2_plus_full_mod_p=",lift(Mod(c,p)/2))
}
quit
