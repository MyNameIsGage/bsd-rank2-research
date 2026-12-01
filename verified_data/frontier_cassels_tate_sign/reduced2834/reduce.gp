mirrorFirst(fc)={
  my(vs=[varlower("s0")]);for(i=1,3,vs=concat(vs,varhigher(Str("s",i),vs[i])));
  my(R=towerRoots(fc,vs),dims=[5,4,3,2],w=sum(i=1,5,R[i]*R[i%5+1]^2));
  my(v=sum(i=1,5,R[i%5+1]*R[i]^2),B=matrix(120,24));
  my(p=1);for(i=1,24,B[,i]=coordsInTower(p,dims,vs)~;p*=w);
  my(ids=Vec(matindexrank(B)[1]),t=coordsInTower(v,dims,vs)~,k=vecextract(B,ids,[1..24])^-1*vecextract(t,ids));
  if(B*k!=t,error("first reversal"));packVector(k);
};

atW(co,w)=subst(Polrev(co[2],'z),'z,w)/co[1];
atAB(co,a,b)=sum(j=0,3,sum(i=0,4,co[2][1+i+5*j]*a^i*b^j))/co[1];
atWBA(co,w,b,a)={
  my(coeff=co[2]);sum(i=0,4,a^i*sum(j=0,1,b^j*subst(Polrev(coeff[48*i+24*j+1..48*i+24*j+24],'z),'z,w)))/co[1];
};
fixedInit(g,dco,mir,f,auto,cc)={
  my(w=Mod('z,Polrev(g,'z)),W=atW(mir,w),d=atW(dco,w));
  if(atW(mir,W)!=w || atW(dco,W)!=d,error("action on first field"));
  my(b=Mod('y,'y^2-(d+1)*'y/2+50*d+217),B=(d+1)/2-b,a=Mod('x,Polrev(f,'x)*b^0),s=atAB(auto,a,b));
  if(atAB(auto,s,B)!=a || s==a,error("second reflection"));
  my(c=atWBA(cc,w,b,a),C=atWBA(cc,W,B,s),delta=s-a);
  if(C!=-c || (atAB(auto,s,B)-s)!=-delta,error("signs of scalar and difference"));
  my(c0=c/delta^5,phi=w*a+W*s);
  if(C/(a-s)^5!=c0 || c0*delta^5!=c || phi!=W*s+w*a,error("fixed quotient"));
  [packVector(coordsInTower(c0,[24,2,5],['z,'y,'x])),packVector(coordsInTower(phi,[24,2,5],['z,'y,'x]))];
};

allEmbeddings(fc,f,k4,auto,co,pc,prime=0)={
  my(R0=if(prime,Vec(polrootsmod(Polrev(fc),prime)),Vec(polroots(Polrev(fc)))),aa=if(prime,Vec(polrootsmod(Polrev(f),prime)),Vec(polroots(Polrev(f)))),dd=sqrtint(poldisc(Polrev(fc))/13),out=List());
  for(n=0,23,my(perm=concat(1,Vec(numtoperm(4,n))+vector(4,i,1)),R=vector(5,i,R0[perm[i]]));
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),d=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/dd);
    my(q='x^2-(d+1)*'x/2+50*d+217,bb=if(prime,Vec(polrootsmod(q,prime)),Vec(polroots(q))));
    foreach(bb,b,foreach(aa,a,my(theta=atWBA(pc,w,b,a),val=atWBA(co,w,b,a));listput(out,[theta,val]))));Vec(out);
};

finiteFixed(fc,f,k4,auto,co,pc,p)={
  my(Q=allEmbeddings(fc,f,k4,auto,co,pc,p),v=vecsort(lift(Q),1));
  if(#v!=240,error("missing embeddings"));
  for(i=1,120,if(v[2*i-1]!=v[2*i] || (i<120 && v[2*i][1]==v[2*i+1][1]),return([p,0])));
  [p,120,lift(v[1]),lift(v[240])];
};

identifyFixed(fc,f,k4,auto,co,pc)={
  my(Q=allEmbeddings(fc,f,k4,auto,co,pc),V=List());
  foreach(Q,pair,my(existing=0);foreach(V,v,if(abs(pair[1]-v[1])<1e-100,existing=1;break));if(!existing,listput(V,pair)));
  if(#V!=120,error("complex orbit size ",#V));
  my(P=prod(i=1,#V,'x-V[i][1]),Q0=sum(i=1,#V,V[i][2]*co[1]*divrem(P,'x-V[i][1])[1]));
  my(p=Vecrev(P),q=Vecrev(Q0),pr=round(real(p)),qr=round(real(q)));
  if(norml2(p-pr)>1e-100 || norml2(q-qr)>1e-100,error("insufficient recognition precision"));
  [pr,qr];
};

verifyFixed(g,dco,f,co,pc,rec)={
  my(w=Mod('z,Polrev(g,'z)),d=atW(dco,w),b=Mod('y,'y^2-(1+d)*'y/2+50*d+217),a=Mod('x,Polrev(f,'x)*b^0));
  my(h=atWBA(pc,w,b,a),y=atWBA(co,w,b,a),P=Polrev(rec[1],'t),Q=Polrev(rec[2],'t));
  my(evalG=z->subst(z,'t,h));
  if(evalG(P)!=0,error("absolute defining polynomial"));
  if(evalG(Q)!=co[1]*y*evalG(deriv(P,'t)),error("codifferent reconstruction"));
  [poldegree(P),poldegree(Q),polisirreducible(P)];
};
