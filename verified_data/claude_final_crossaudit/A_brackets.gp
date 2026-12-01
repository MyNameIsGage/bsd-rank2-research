/* Claude independent audit A: two-prime Kolyvagin brackets on 389a1, q=5, K=Q(sqrt(-7)).
   Own implementation (not copied): enumerate admissible b<=10000; localize P,Q (on E) and U (on E^-7) at b by
   X -> [#G/5]X, discrete log against the lexicographically first nonzero 5-torsion point of G (x then y in [0,b)). */
default(parisize,2*10^8);
E=ellinit([0,1,1,-2,0]); Et=ellinit([0,-7,7,-98,-98]);
P=[0,0]; Q=[1,0]; U=[16,22]; R=elladd(E,P,ellneg(E,Q));
print("checks: onP ",ellisoncurve(E,P)," onQ ",ellisoncurve(E,Q)," onU ",ellisoncurve(Et,U)," R ",R," minimal(-7 twist) ",ellminimalmodel(ellinit(elltwist(E,-7)))[1..5]," rankEt ",ellrank(Et)[1..2]);
first5(Eb,b)={my(y,Pt);for(x=0,b-1,my(r=Mod(x,b)^3*Eb.a2*0, f, pts=List());
   pts=ellordinate(Eb,x); pts=vecsort(apply(t->lift(t),pts));
   for(k=1,#pts, Pt=[Mod(x,b),Mod(pts[k],b)]; if(ellmul(Eb,Pt,5)==[0], return(Pt))));
   error("no 5-torsion")};
dlog5(Eb,Y,B)={for(k=0,4, if(ellmul(Eb,B,k)==Y, return(k))); error("not in <B>")};
loc(Ec,X,b)={my(Eb=ellinit(Ec,b),N=ellcard(Ec,b),B,Y); if(N%5,error("5!|#G"));
   B=first5(Eb,b); Y=ellmul(Eb,[Mod(X[1],b),Mod(X[2],b)],N/5); dlog5(Eb,Y,B)};
adm(b)=isprime(b)&&b!=5&&b!=7&&b!=389&&kronecker(-7,b)==-1&&(b+1)%5==0&&ellap(E,b)%5==0;
L=select(adm,[2..10000]);
print("admissible count (incl 19): ",#L," first: ",L[1..min(8,#L)]);
{
 v19=[loc(E,P,19),loc(E,Q,19)]; u19=loc(Et,U,19);
 print("b=19 v=",v19," u=",u19," #E(F19)=",ellcard(E,19)," #Et(F19)=",ellcard(Et,19)," ord U mod 19=",ellorder(ellinit(Et,19),[Mod(16,19),Mod(22,19)]));
 rows=List();
 foreach(L,b, if(b==19,next);
   my(v=[loc(E,P,b),loc(E,Q,b)],u=loc(Et,U,b),d=(v[1]-v[2])%5,
      M=matrix(2,2,i,j,if(i==1,v19[j],v[j]))*Mod(1,5), r=matrank(M),
      Bb=ellmul(ellinit(E,b),[Mod(-1,b),Mod(-2,b)],-(b+1-ellap(E,b))/5));
   listput(rows,[b,ellap(E,b),v,u,d,r,if(Bb==[0],"O",lift(Bb))]));
 rows=Vec(rows);
 for(i=1,#rows, write("A_brackets_rows.txt", rows[i]));
 my(both=select(r->r[5]!=0&&r[4]!=0,rows),one=select(r->r[5]!=0&&r[4]==0,rows),zero=select(r->r[5]==0,rows));
 print("pairs ",#rows,"  delta_b!=0 (=> kappa!=0 only via Codex reciprocity) ",#both+#one,"  both(delta,u!=0) ",#both,"  only-b(u=0) ",#one,"  zero(delta=0) ",#zero);
 print("only-b list ",apply(r->r[1],one)); print("zero list ",apply(r->r[1],zero));
 print("zero with v_b=(0,0): ",apply(r->r[1],select(r->r[3]==[0,0],zero)));
 print("rank2 count ",#select(r->r[6]==2,rows));
 foreach([349,419,509,1049],bb, my(k=select(r->r[1]==bb,rows)[1]); print(k));
}
