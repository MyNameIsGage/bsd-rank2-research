\\ PARI/GP. Compare the geometric theta digit against normalized regulators.
\\ The points are full Cremona bases in affine coordinates. See the synthesis for sources.
res(x,p,n)=lift(Mod(lift(x),p^n));
run(label,model,basis,N,p,expected,unit)={
  my(E=ellinit(model),a=ellap(E,p),m=1+p-a,s=ellpadics2(E,p,3));
  my(L=log(1+p+O(p^15)),R=ellpadicregulator(E,p,if(p>1000,5,12),basis)/L^2);
  my(v=valuation(R,p),err=padicprec(R,p),e2=E.b2-12*s);
  if(ellglobalred(E)[1]!=N || E.disc%p==0 || a%p==0 || m%p==0,error("curve/prime"));
  if(!prod(i=1,#basis,ellisoncurve(E,basis[i])),error("points"));
  if(err<v+1 || padicprec(e2,p)<1 || v!=expected || res(R/p^v,p,1)!=unit,error("height digits"));
  my(t=res((e2^2-E.c4)/12,p,1));
  print([label,p,a,E.c4,res(e2,p,1),t,v,res(R/p^v,p,1),err]);
};
main()={
print("label, q, trace, c4, E2 mod q, theta(E2) mod q, v(R_gamma), leading unit, absolute precision");
run("389a1",[0,1,1,-2,0],[[0,0],[1,0]],389,16231,1,1930);
run("709a1",[0,-1,1,-2,0],[[0,0],[-1,0]],709,7,2,1);
run("17856j1",[0,0,0,-3084,141296],[[254,3968],[-2,384]],17856,757,2,261);
run("65088bm1",[0,0,0,6,574],[[5,27],[-7/4,189/8]],65088,5,5,3);
};
iferr(main(),e,print(e);quit(1));
quit(0);
