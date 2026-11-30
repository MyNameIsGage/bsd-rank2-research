\\ Direct PARI/GP checks on y^2+y=x^3+x^2-2x.
\\ From the repository root, run gp -fq verified_data/lifting_test/verify_symbols.gp
\\ Ota Def. 2.1: positive Neron component period and path infinity -> a/r.
\\ The odd part cancels under projection to the odd-order ray quotient.
need(ok, msg) = if(!ok, error(msg));

test(q,r,g,expected_bins,expected_theta,expected_coords) = {
  my(model=[0,1,1,-2,0], E=ellinit(model));
  my(M, sym, a=1, histogram=vector(q), moment, n, local_coords);
  need(isprime(r) && znorder(Mod(g,r)) == r-1, "ray generator");
  need(valuation(r-1,q) == 2, "ray degree");
  [M,sym]=msfromell(E,1);
  for(i=0,r-2,
    histogram[1+i%q] += mseval(M,sym,[oo,a/r]);
    a = (a*g)%r;
  );
  need(histogram == expected_bins, "character-class histogram");
  \\ Theta uses sigma^i, whereas Ota expands in (sigma^-1-1).
  \\ Read inverse exponents directly; (1+X)^q=1 modulo (q,X^3).
  moment=vector(3,k,
    lift(Mod(sum(j=0,q-1,binomial((-j)%q,k-1)*histogram[1+j]),q))
  );
  need(moment == [0,0,expected_theta], "augmentation coefficients");
  n=ellcard(ellinit(model,q));
  local_coords=vector(2,i,
    my(U=ellmul(E,[i-1,0],n), t=-U[1]/U[2]);
    need(valuation(t,q)>=1,"formal group input");
    lift(Mod(t/q,q))
  );
  need(n%q && local_coords==expected_coords, "formal logarithms mod q^2");
  \\ Tr(c_r)=-c_1, log(c_1)=q/n. By the projection formula and
  \\ global reciprocity the point-first Tate-dual coordinates at r
  \\ equal +(local point coordinates at q) times the second moment.
  print("q=",q," r=",r," primitive_root=",g);
  print("symbol sums by exponent mod q = ",histogram);
  print("moments in sigma^-1-1 mod q = ",moment);
  print("P,Q relative to c_1 mod q = ",local_coords);
  print("point-first Tate-dual residue at r = ",lift(Mod(moment[3],q)*local_coords));
};
run() = {
  print("PARI version ", version());
  test(7,38711,7,[12,12,-2,-10,0,-10,-2],6,[3,5]);
  test(11,2678941,2,[24,60,90,-258,332,-496,332,-258,90,60,24],9,[9,6]);
  test(13,6016063,3,[-752,816,-1122,866,866,-1122,816,-752,552,630,-1980,630,552],6,[1,12]);
};
iferr(run(), err, print("ERROR: ",err); quit(1));
quit(0)
