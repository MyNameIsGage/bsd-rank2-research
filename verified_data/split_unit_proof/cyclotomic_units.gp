\\ Run with gp -fq verified_data/split_unit_proof/cyclotomic_units.gp
\\ 389a1, full real Neron period, trivial branch, T=(1+q)^s-1.
\\ Sources for the exact full-period c2 residues modulo q^2 below:
\\ q=5: verified_data/prime16231/quadrature_controls.log
\\ q=7,11,13: verified_data/ota_audit/cyclotomic.gp (exhaustive depth-three sum)
\\ q=16231: verified_data/prime16231/certificate_16231.json
\\ Reg_gamma and the ordinary Euler multiplier follow Stein-Wuthrich, sections
\\ 4.4 and 5.1, https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=18
\\ PARI's ellpadicregulator is the cyclotomic Gram determinant at ordinary q:
\\ https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator
default(parisizemax, 600000000);

require(ok, msg) = if(!ok, error(msg));
res(x, q, n) = lift(Mod(lift(x), q^n));

run() = {
  my(E=ellinit([0,1,1,-2,0]), pts=[[0,0],[1,0]]);
  my(primes=[5,7,11,13,16231], full_c2=[24,33,42,81,154746354]);
  require(E.disc==389 && ellglobalred(E)[1]==389, "model");
  print("PARI ",version(),"; 389a1 [0,1,1,-2,0]; basis ",pts);
  print("Full real period, trivial character, gamma=1+q, c2=[T^2]L.");
  print("q a_q alpha e=(1-1/alpha)^2 R_gamma c2 [all mod q^2]; quotient and modulus");
  for(i=1,#primes,
    my(q=primes[i], a=ellap(E,q), precision=6);
    my(h=log(1+q+O(q^9)), roots, alpha, e, reg, reg_check, analytic);
    my(c=full_c2[i]+O(q^2), ratio, n);
    require(E.disc%q && a%q, "requires good ordinary reduction");
    roots=select(x->valuation(x,q)==0,polrootspadic('X^2-a*'X+q,q,precision));
    require(#roots==1, "ordinary unit root");
    alpha=roots[1];
    require(padicprec(alpha,q)>=2 && res(alpha^2-a*alpha+q,q,2)==0, "Hensel precision");
    e=(1-1/alpha)^2;
    reg=ellpadicregulator(E,q,precision,pts)/h^2;
    reg_check=ellpadicregulator(E,q,4,pts)/h^2;
    require(min(padicprec(reg,q),padicprec(reg_check,q))>=2 && valuation(reg-reg_check,q)>=2, "height precision");
    if(q<100,
      \\ Taylor coefficient = second derivative / 2!, and the connected-period
      \\ PARI symbol needs division by 2 for 389a1. Rank forces c0=c1=0.
      analytic=ellpadicL(E,q,5,[0,0],2,1)/(4*h^2);
      require(padicprec(analytic,q)>=2 && res(analytic,q,2)==full_c2[i], "archived analytic sum");
    );
    ratio=c/(e*reg); n=2-valuation(e*reg,q);
    require(n>0 && padicprec(ratio,q)>=n && valuation(ratio,q)==0, "quotient precision");
    print(q," ",a," ",res(alpha,q,2)," ",res(e,q,2)," ",res(reg,q,2)," ",res(c,q,2),"; ",res(ratio,q,n)," mod ",q^n);
  );
};
iferr(run(),err,print("ERROR ",err);quit(1)); quit(0)
