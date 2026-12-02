\\ Emit one integer per line, in projective-index order, on standard output.
\\ The symbol is Re(2*pi*i*integral f dz)/E.omega[1], from the first
\\ endpoint to the second. Each row (c,d) is the bottom row of an SL2 lift.
projective_index(c,d,N) = if(c % N == 0, N, lift(Mod(d,N)/c));

generate() = {
  my(E = ellinit([0,1,1,-2,0]), N = 389);
  my(M, plus, table = vector(N+1), edge, c, d, s, u, uu);
  if(ellglobalred(E)[1] != N || E.disc != 389, error("wrong curve"));
  [M,plus] = msfromell(E,1);
  for(i=0,N,
    \\ Use [0,-1;1,i] for finite indices and I for infinity.
    edge = if(i==N, [oo,0], [0, if(i==0, oo, -1/i)]);
    table[i+1] = mseval(M,plus,edge);
  );
  if(denominator(table) != 1, error("nonintegral table"));
  for(i=0,N,
    [c,d] = if(i==N, [0,1], [1,i]);
    s = projective_index(d,-c,N);
    u = projective_index(d,-c-d,N);
    uu = projective_index(-c-d,c,N);
    if(table[i+1] + table[s+1] != 0, error("S-relation at ",i));
    if(table[i+1] + table[u+1] + table[uu+1] != 0, error("U-relation at ",i));
  );
  \\ Independent scale and orientation check. The primitive real character
  \\ modulo 5 has Gauss sum +sqrt(5). Its character sum of the [oo,a/5]
  \\ values should be the nonzero sqrt(5)*L(E twisted by 5,1)/Omega_conn.
  my(twistSum = sum(a=1,4,kronecker(5,a)*mseval(M,plus,[oo,a/5])));
  my(analytic = sqrt(5)*lfun(elltwist(E,5),1)/E.omega[1]);
  if(twistSum == 0 || abs(twistSum-analytic) > 1e-20,
     error("twist normalization: ", twistSum," vs ",analytic));
  for(i=1,#table, print(table[i]));
};

iferr(generate(), e, print1(Str(e),"\n"); quit(1));
quit;
