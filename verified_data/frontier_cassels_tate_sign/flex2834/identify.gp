read("payload.gp");
run()={
  my(f=payload()[1],F=ellinit([1,0,0,-607,5721]),P=[-10,109],mapx=ellxn(F,5,'z),fibre=mapx[1]-P[1]*mapx[2]);
  print("division polynomial ",fibre);
  if(!polisirreducible(fibre),error("division field not degree 25"));
  my(emb=nfisincl(fibre,f,1));
  if(emb==0,error("not isomorphic"));
  my(xx=Mod(emb,f),df=(deriv(mapx[1])*mapx[2]-mapx[1]*deriv(mapx[2]))/mapx[2]^2);
  my(YY=5*(2*P[2]+F.a1*P[1]+F.a3)/subst(df,'z,xx),yy=(YY-F.a1*xx-F.a3)/2);
  if(!ellisoncurve(F,[xx,yy])||ellmul(F,[xx,yy],5)!=P,error("division check"));
  print("x_F(S) = ",emb);
  print("y_F(S) = ",lift(yy));
  my(rev=nfisincl(f,fibre,1));
  if(subst(lift(rev),'z,xx)!=Mod('z,f),error("inverse embedding"));
  print("x2/x1 = ",lift(rev));
  print("rational field identification and [5]S=P1 verified");
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
