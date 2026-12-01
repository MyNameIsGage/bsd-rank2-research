/* Claude audit C2: exact test of the step in C_mu.gp that sets the 3 imprimitive Fourier components (trivial and
   the two order-3 characters of (Z/27)^x mod +-1) to zero when a_3 = 0 and L(E,1) = 0.  Exact msinit symbols, scale-free:
   with m_j = M^+(4^j/27), the claim is  sum_{j = i mod 3} m_j = 0  for i = 0,1,2.  Negative control: a_3 != 0. */
default(parisizemax,4*10^9); default(parisize,5*10^8);
imp(a)={my(E=ellinit(a),M,xp,m,s); [M,xp]=msfromell(E,1); m=vector(9,j,mseval(M,xp,[4^(j-1)/27,oo]));
  s=vector(3,i,sum(j=1,9,if((j-1)%3==i-1,m[j],0)));
  print(a," N=",ellglobalred(E)[1]," a3=",ellap(E,3)," L(1)=",round(lfun(E,1),&e)," m=",m," class sums=",s)};
imp([0,0,1,1,0]); imp([1,-1,1,-3,2]); imp([1,-1,0,-29,69]);
print("negative control (a_3 != 0):"); imp([0,0,1,-1,0]);
