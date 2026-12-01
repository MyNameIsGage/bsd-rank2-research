/* Claude independent audit B: multi-field mutually detecting conductors on 389a1 (Codex frontier_twoprime table).
   For each (D,q,c,s): admissibility, projective rows of P=(0,0),Q=(1,0) at c and s (first nonzero coord -> 1),
   independence, and survival of a saturated generator of the rank-one twist E^D at c and s. Own code. */
default(parisize,4*10^8);
E=ellinit([0,1,1,-2,0]); P=[0,0]; Q=[1,0];
firstq(Eb,b,q)={for(x=0,b-1, my(pts=vecsort(apply(t->lift(t),ellordinate(Eb,x)))); for(k=1,#pts, my(Pt=[Mod(x,b),Mod(pts[k],b)]); if(ellmul(Eb,Pt,q)==[0],return(Pt)))); error("none")};
dlogq(Eb,Y,B,q)={for(k=0,q-1, if(ellmul(Eb,B,k)==Y, return(k))); error("not cyclic")};
loc(Ec,X,b,q)={my(Eb=ellinit(Ec,b),N=ellcard(Ec,b)); if(N%q,error("q!|#G")); dlogq(Eb,ellmul(Eb,[Mod(X[1],b),Mod(X[2],b)],N/q),firstq(Eb,b,q),q)};
adm(D,q,b)=isprime(b)&&(q*D*389)%b!=0&&kronecker(D,b)==-1&&(b+1)%q==0&&ellap(E,b)%q==0;
nrm(v,q)={my(i=if(v[1]%q,1,2)); if(v==[0,0],return(v)); lift(Mod(v,q)/v[i])};
T=[[-11,7,461,1063],[-19,7,1063,1637],[-7,11,593,5851],[-7,13,727,857],[-7,17,2243,2957],[-7,19,10639,13831],[-7,23,3541,5059],[-7,29,2957,8699],[-7,31,9733,10477],[-7,37,9397,38923],[-7,41,32143,35423],[-7,43,12641,51427],[-7,47,22277,61381],[-19,5,509,599],[-19,13,6421,6473]];
{
 my(tw=Map());
 foreach([-7,-11,-19],D, my(Et=ellminimalmodel(ellinit(elltwist(E,D))),g=ellrank(Et)); if(g[1]!=1,error("twist rank")); mapput(tw,D,[Et,g[4]]); print("D=",D," twist ",Et[1..5]," N=",ellglobalred(Et)[1]," gen ",g[4]));
 foreach(T,t, my([D,q,c,s]=t,[Et,G]=mapget(tw,D),U,ok,vc,vs,uc,us,dt);
   U=ellsaturation(Et,G,q)[1];
   ok=[adm(D,q,c),adm(D,q,s)];
   vc=[loc(E,P,c,q),loc(E,Q,c,q)]; vs=[loc(E,P,s,q),loc(E,Q,s,q)];
   uc=loc(Et,U,c,q); us=loc(Et,U,s,q); dt=matdet(Mod([vc[1],vc[2];vs[1],vs[2]],q));
   print(Str("D=",D," q=",q," c=",c," s=",s," adm=",ok," vc~",nrm(vc,q)," vs~",nrm(vs,q)," det!=0:",dt!=0," u_c!=0:",uc!=0," u_s!=0:",us!=0)));
}
