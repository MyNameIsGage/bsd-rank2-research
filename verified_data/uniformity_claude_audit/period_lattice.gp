/* Optimality / Manin-constant evidence from the newform alone (no modular-symbol objects).
   For gamma = [a,b; c,d] in Gamma0(N) with c = N*k, the period
       2 pi i * int_{tau}^{gamma tau} f(z) dz = F(gamma tau) - F(tau),  F(tau) = sum a_n/n q^n,
   equals the closed-path period {oo -> a/c}.  With tau = (-d + i)/c both endpoints have Im = 1/c.
   We express each period in the basis [omega1, omega2] of the Neron lattice of E and report
   the coordinates and the index of the lattice they generate. */
default(parisizemax, 4*10^9);
default(realprecision, 40);

Fq(an, tau) = { my(qq = exp(2*Pi*I*tau), s = 0., qn = 1.); for(n = 1, #an, qn *= qq; s += an[n] / n * qn); s; }

lattice_check(a, nper) =
{
  my(E = ellinit(a), N = ellglobalred(E)[1], om = E.omega, c = N, nmax, an, rows = List(), cnt = 0, d = 0);
  nmax = ceil(9.5 * c); an = ellan(E, nmax);
  print("curve ", a, " N=", N, " omega=", om, " nmax=", nmax);
  while(cnt < nper,
    d++; if(gcd(d, c) != 1, next);
    my(aa = lift(Mod(d, c)^-1), bb = (aa*d - 1) / c, tau = (-d + I) / c, gt, per, xy, M);
    gt = (aa*tau + bb) / (c*tau + d);
    per = Fq(an, gt) - Fq(an, tau);
    M = [real(om[1]), real(om[2]); imag(om[1]), imag(om[2])];
    xy = matsolve(M, [real(per); imag(per)]);
    print("  gamma=[", aa, ",", bb, ";", c, ",", d, "]  period=", per, "  coords=", xy~, "  max|coord-round|=", vecmax(abs(xy - round(xy))));
    listput(rows, round(xy)~); cnt++);
  my(Mat0 = Mat(Vec(rows)~));
  my(H = mathnf(matconcat(Vec(rows)~)~));
  print("  lattice of sampled periods in Neron basis: HNF ", H, "  index ", if(#H, abs(matdet(H)), "rank<2"));
}

lattice_check([0,1,1,-2,0], 8);
lattice_check([0,1,1,-8,-6], 40);
lattice_check([0,0,0,-7,36], 8);
lattice_check([0,0,0,-212,1184], 8);
quit;
