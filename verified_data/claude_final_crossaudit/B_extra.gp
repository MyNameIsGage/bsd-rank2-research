/* Claude audit B3: the certificates behind the q=7 and D=-19 rows, the Heegner hypothesis and the 857@13 switch. */
default(parisizemax,8*10^9); default(parisize,10^9);
E=ellinit([0,1,1,-2,0]);
foreach([-7,-11,-19],D, print("kronecker(",D,",389) = ",kronecker(D,389),"  class number h(",D,") = ",qfbclassno(D)));
foreach([[5,-19],[7,-11],[7,-19],[13,-19],[13,-7],[5,-7]],t, my([q,D]=t); print("q=",q," D=",D,"  E:",ellpadiclambdamu(E,q),"  twist via D:",ellpadiclambdamu(E,q,D)));
/* 857 at q=13: admissible for -7 and -19?  twist generator survives? */
firstq(Eb,b,q)={for(x=0,b-1, my(pts=vecsort(apply(t->lift(t),ellordinate(Eb,x)))); for(k=1,#pts, my(Pt=[Mod(x,b),Mod(pts[k],b)]); if(ellmul(Eb,Pt,q)==[0],return(Pt)))); error("none")};
loc(Ec,X,b,q)={my(Eb=ellinit(Ec,b),N=ellcard(Ec,b),B=firstq(Eb,b,q),Y=ellmul(Eb,[Mod(X[1],b),Mod(X[2],b)],N/q)); for(k=0,q-1, if(ellmul(Eb,B,k)==Y, return(k))); error("not cyclic")};
{foreach([-7,-19],D, my(Et=ellminimalmodel(ellinit(elltwist(E,D))),U=ellsaturation(Et,ellrank(Et)[4],13)[1]);
  print("857@13 D=",D,": inert ",kronecker(D,857)==-1,"  13|858 ",858%13==0,"  13|a_857 ",ellap(E,857)%13==0,"  u_857=",loc(Et,U,857,13)));}
