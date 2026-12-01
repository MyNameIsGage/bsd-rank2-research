read("geometry.gp");read("jets.gp");read("payload.gp");
at(s,a)=subst(lift(s),'z,a);
cyclic(p,verifyOpposite=0)={
  my(v=payload(),f=v[1],zs=polrootsmod(f,p),data=readstr("identify.txt"),F=ellinit([1,0,0,-607,5721],p));
  my(sx=polyAfter(data[2],"x_F(S) = "),sy=polyAfter(data[3],"y_F(S) = "));
  my(D=apply(z0->apply(V->at(V,z0),v[2]),zs),Js=apply(B->jetAt(B[2],B[4],B[5],5),D));
  my(S=apply(t->[at(sx,t),at(sy,t)],zs),indices=Map());for(i=1,25,mapput(indices,S[i],i));
  my(Ts=concat(apply(xx->apply(yy->[xx,yy],ellordinate(F,xx)),polrootsmod(elldivpol(F,5),p))));
  my(W=regC(eliminant('z),f,p,0),R=regC(eliminant('z),f,p,lift(W[2])+1),non=0,prev);
  if(W==R,error("controls coincide"));
  if(verifyOpposite,print("completely split prime ",p," nonflex controls ",lift(W)," ",lift(R)));
  if(Vec(minors(W[2],W[3],W[4],W[5]))!=[0,0,0,0,0]||Vec(minors(R[2],R[3],R[4],R[5]))!=[0,0,0,0,0],error("nonflex control"));
  print("rows [T_F, each of five lines [first flex, cyclic norm target, fifth-power residue]]");
  for(t=1,24,
    my(T=Ts[t],P=apply(B->mapget(indices,elladd(F,B,T)),S),seen=vector(25),targets=List());
    for(z0=1,25,if(seen[z0],next);
      my(i=z0,NW=1,NR=1,velu=ellisogeny(F,T),V=ellisogenyapply(velu[2],S[z0]));
      for(m=1,5,
        if(seen[i]||ellisogenyapply(velu[2],S[i])!=V,error("line cycle"));seen[i]=1;
        my(j=P[i],jp=P[j],n=mapget(indices,ellsub(F,S[i],ellmul(F,T,2))));
        my(up=sec(Js,[i,i,i,jp,n]),dn=sec(Js,[i,i,j,j,n]));
        NW*=W*up/(W*dn);NR*=R*up/(R*dn);i=j
      );
      if(i!=z0||NW!=NR,error("cyclic norm dependent on evaluation"));
      my(r=NW^((p-1)/5));if(r!=1,non++);listput(targets,[z0,lift(NW),lift(r)])
    );
    if(#targets!=5,error("line partition"));
    if(t%2,prev=Vec(targets),if(prev!=Vec(targets),error("opposite-generator norm targets differ")));
    print([lift(T),Vec(targets)])
  );
  print("non-fifth-power targets ",non," of 120");if(!non,error("no nontrivial target"));
  if(verifyOpposite,print("60 opposite-generator equalities verified"));
  print("PASS")
};
sec(Js,idx)={
  my(v=vecsort(idx),A=matrix(5,5),r=0);
  for(i=1,5,if(i==1||v[i]!=v[i-1],r=1,r++);A[i,]=Js[v[i]][r,]);
  my(K=matker(A));if(matsize(K)!=[5,1],error("incidence"));
  my(L=K[,1]);L/L[vecmax(select(k->L[k]!=0,[1,2,3,4,5]))]
};
regC(C0,f,p,start)={
  for(a=start,start+100,
    my(r=Mod(a,p),ds=polrootsmod(subst(C0,'z,r),p));
    if(subst(f,'z,r)==0,next);
    foreach(ds,d,my(pair=plane(r,'x,d),g=gcd(pair[1],pair[2]));
      if(poldegree(g)!=1,next);
      my(c=-polcoef(g,0,'x)/polcoef(g,1,'x));
      if(plane(r,c,d)==[0,0],return([1,r,bFrom(r,c,d),c,d]))
    )
  );
  error("missing controls")
};
