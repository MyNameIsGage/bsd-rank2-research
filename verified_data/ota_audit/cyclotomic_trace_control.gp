\\ Run with gp -fq verified_data/ota_audit/cyclotomic_trace_control.gp.
\\ Mod-7 bare tame Hessians at primes with matching trace and first log digit.
require(ok, msg) = if(!ok, error(msg));

check_prime(E, M, phi, r, expected_bins, expected_h, expected_common_h) = {
  my(g=lift(znprimroot(r)), order=ellgroup(E,r));
  my(a=1, bins=vector(7), half=(r-1)/2, h, e, common_h);
  require(isprime(r) && valuation(r-1,7)==2,"ray conditions");
  require((r-1)/49%7==5 && ellap(E,r)==-8034,"trace or first log digit");
  require(#order==2 && order[2]%7==0,"full rational 7-torsion");
  \\ For A=(F-1)/7, det(A)=#E(F_r)/49 and log(F)/7=A modulo 7.
  require((ellap(E,r)-2)/7%7==0 && vecprod(order)/49%7==1,"trace and determinant of A");
  require(polisirreducible(Mod(1,7)*'x^2+1),"conjugacy class of A");
  require(znorder(Mod(g,r))==r-1 && half%7==0,"primitive root or parity");
  \\ The second half pairs via g^(j+half)=-g^j. The plus symbol is even.
  for(j=0,half-1,
    bins[1+j%7]+=2*mseval(M,phi,[oo,a/r]);
    a=(a*g)%r;
  );
  require(a==r-1 && bins==expected_bins && vecsum(bins)==0,"symbol bins");
  h=lift(Mod(sum(j=0,6,binomial((-j)%7,2)*bins[j+1]),7));
  require(h==expected_h,"Hessian");
  require(znorder(Mod(28,r))==r-1,"shared primitive root");
  e=znlog(Mod(28,r),Mod(g,r))%7;
  common_h=lift(Mod(sum(j=0,6,binomial((-j)%7,2)*bins[1+(e*j)%7]),7));
  require(common_h==expected_common_h,"Hessian for common generator");
  print("r=",r," g=",g," a_r=-8034 group=",order," bins=",bins,
        " h=",h," h with g=28: ",common_h);
};

run() = {
  my(E=ellinit([0,1,1,-2,0]), M,phi);
  [M,phi]=msfromell(E,1);
  require(E.disc==389 && denominator(phi)==1,"curve or plus-symbol lattice");
  check_prime(E,M,phi,29827183,[114,1726,-940,-940,1726,114,-1800],0,0);
  check_prime(E,M,phi,27992819,[812,812,-2586,4026,-4504,4026,-2586],3,5);
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
