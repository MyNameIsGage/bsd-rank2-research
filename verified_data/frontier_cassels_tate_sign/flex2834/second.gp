read("geometry.gp");read("jets.gp");read("payload.gp");
at(s,a)=subst(lift(s),'z,a);
regular(C0,f,p)={
  for(a=0,100,
    my(r=Mod(a,p),ds=polrootsmod(subst(C0,'z,r),p));
    if(subst(f,'z,r)==0,next);
    foreach(ds,d,my(pair=plane(r,'x,d),g=gcd(pair[1],pair[2]));
      if(poldegree(g)!=1,next);
      my(c=-polcoef(g,0,'x)/polcoef(g,1,'x));
      if(plane(r,c,d)==[0,0],return([1,r,bFrom(r,c,d),c,d]))
    )
  );
  error("no regular control point")
};
run()={
  my(p=246641,v=payload(),f=v[1],zs=polrootsmod(f,p),data=readstr("identify.txt"));
  my(sx=polyAfter(data[2],"x_F(S) = "),sy=polyAfter(data[3],"y_F(S) = "),F=ellinit([1,0,0,-607,5721],p));
  if(#zs!=25,error("not completely split"));
  my(D=apply(z0->apply(V->at(V,z0),v[2]),zs),H=apply(z0->apply(V->at(V,z0),v[3])~,zs),Js=apply(B->jetAt(B[2],B[4],B[5],5),D));
  my(S=apply(t->[at(sx,t),at(sy,t)],zs),indices=Map());
  for(i=1,25,
    if(ellmul(F,S[i],5)!=[-10,109]*Mod(1,p),error("division mark"));
    mapput(indices,S[i],i);
    if((Js[i]*H[i])[1..5]!=[0,0,0,0,0]~,error("reduced flex jets"))
  );
  my(Ts=apply(xx->[xx,ellordinate(F,xx)[1]],polrootsmod(elldivpol(F,5),p)),W=regular(eliminant('z),f,p));
  if(#Ts!=12,error("torsion modulo sign"));
  my(forms=List(),dataRows=List());
  for(i=1,25,for(j=1,12,
    my(T=Ts[j],iP=mapget(indices,elladd(F,S[i],T)),iM=mapget(indices,ellsub(F,S[i],T)));
    my(A=matconcat([vecextract(Js[i],7,31);Mat(D[iP]);Mat(D[iM])]),ker=matker(A));
    if(matsize(ker)!=[5,1],error("mixed hyperplane not unique"));
    my(L=ker[,1]);L/=L[vecmax(select(k->L[k]!=0,[1,2,3,4,5]))];
    my(t3=(Js[i]*L)[4],h5=(Js[i]*H[i])[6],vP=D[i]*H[iP],vM=D[i]*H[iM]);
    if(t3==0||(Js[iP]*L)[2]==0||(Js[iM]*L)[2]==0,error("missing exact contact"));
    my(k=t3^5/(h5^3*vP*vM),q=(W*L)^5/((W*H[i])^3*(W*H[iP])*(W*H[iM])));
    if(k!=q,error("fifth-power scalar mismatch"));
    listput(forms,Vec(lift(L)));listput(dataRows,[i,lift(T[1]),iP,iM,Vec(lift(L)),lift(k)])
  ));
  if(#Set(Vec(forms))!=300,error("duplicate hyperplanes"));
  print("prime ",p," nonflex control ",lift(W));
  print("flex abscissas ",lift(zs));
  print("rows [flex index,x(T_F),plus index,minus index,linear form,fifth-power scalar]");
  foreach(Vec(dataRows),row,print(row));
  print("300 distinct hyperplanes, contact orders (3,1,1) and 300 fifth-power constants checked");
  print("PASS")
};
run();
quit;
