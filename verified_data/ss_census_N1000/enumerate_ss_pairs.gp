default(realprecision, 28);
default(parisizemax, 512000000);
P50K = primes([5, 49999]);
print("NPRIMES_5_50K=", #P50K);
{
my(E = ellinit([0,1,1,-2,0]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [0, 0], Q = [1, 0]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "389a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,0,0,0,1]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [0, 1], Q = [-1, 1]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "433a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,-1,0,-4,4]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [2, 0], Q = [1, 0]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "446d1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,1,1,-15,16]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [2, -2], Q = [4, 4]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "563a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,1,1,-4,2]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 0], Q = [0, 1]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "571b1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,0,0,-4,3]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 0], Q = [2, 1]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "643a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,0,1,-13,18]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 2], Q = [3, 2]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "655a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,0,0,-7,10]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 2], Q = [3, 4]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "664a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,-1,1,0,2]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [0, 1], Q = [3, 4]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "681c1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,1,1,-12,12]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [3, 3], Q = [1, 1]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "707a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,-1,1,-2,0]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [0, 0], Q = [-1, 0]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "709a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,0,1,-5,0]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [-1, 2], Q = [3, 2]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "718b1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([1,0,1,-3,2]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 0], Q = [-1, 2]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "794a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,1,1,1,6]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [4, 9], Q = [-3/4, 15/8]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "817a1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,0,0,-4,1]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [0, 1], Q = [2, 1]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "916c1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,0,0,-19,34]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [1, 4], Q = [3, 2]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "944e1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,-1,1,-5,-3]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [-1, 0], Q = [-3/4, -3/8]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "997b1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
{
my(E = ellinit([0,-1,1,-24,54]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [3, 0], Q = [1, 5]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "997c1", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}
quit;
