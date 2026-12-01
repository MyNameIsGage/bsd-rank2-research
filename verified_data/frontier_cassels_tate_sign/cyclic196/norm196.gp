E196()=ellinit([1,-1,0,-672055191,-6705708066275]);
difference196(row,nums,den,f)={
  my(Q=forms(row),E=E196(),a=Mod('z,Polrev(f,'z)));
  my(q=divrem(Polrev(f,'y)*a^0,'y-a,'y));if(q[2]!=0,error("missing root"));
  my(v=Mod('y,q[1]),P=apply(c->subst(Polrev(c,'z),'z,a)/den,nums)~);
  my(ch=pointedChart(Q,P),u0=mappedResidual(row,Q,ch,E)[2]);
  my(A=pairDifference(a,v,ch,u0,nums,den,E),B=pairDifference(v,a,ch,u0,nums,den,E));
  if(!ellisoncurve(E,A)||B!=ellneg(E,A)||A==B||ellmul(E,A,5)==[0],error("ordered difference"));
  vector(2,k,my(c=vector(20,i,polcoef(lift(polcoef(lift(A[k]),(i-1)\5,'y)),(i-1)%5,'z)));packVector(c))
};
diffPoint(ac,r,s)=vector(2,k,sum(i=0,4,sum(j=0,3,ac[k][2][1+i+5*j]*r^i*s^j))/ac[k][1]);
orbit196(fc,ac)={
  my(v0=varlower("s0"),vs=[v0]);for(i=1,3,vs=concat(vs,varhigher(Str("s",i),vs[i])));
  my(R=towerRoots(fc,vs),E=E196(),dims=[5,4,3,2],A=vector(5,i,diffPoint(ac,R[i],R[i%5+1])),S=[0],H=matrix(5,5));
  for(i=1,5,if(!ellisoncurve(E,A[i]),error("orbit difference off E"));S=elladd(E,S,A[i]);
    my(P=ellneg(E,A[i]));H[i,]=[1,P[1],P[2],P[1]^2,P[1]*P[2]]);
  if(S!=[0]||#Set(A)!=5,error("orbit sum"));
  my(ker=matker(H));if(matsize(ker)[2]!=1||!ker[5,1],error("kernel"));
  my(c=-ker[,1]/ker[5,1]);if(H*c!=vector(5)~,error("vanishing at negatives"));
  my(w=sum(i=1,5,R[i]*R[i%5+1]^2),v=1,B=matrix(120,24));
  for(i=1,24,B[,i]=coordsInTower(v,dims,vs)~;v*=w);
  my(piv=Vec(matindexrank(B)[1]));if(#piv!=24,error("cyclic fixed field"));
  my(Bi=vecextract(B,piv,[1..24])^-1,getco=p->Bi*vecextract(coordsInTower(p,dims,vs)~,piv));
  my(pc=concat(Vec(-getco(v)),1));if(subst(Polrev(pc),x,w)!=0,error("cyclic field polynomial"));
  my(co=apply(getco,Vec(c)));for(i=1,5,if(B*co[i]!=coordsInTower(c[i],dims,vs)~,error("cyclic descent")));
  my(X=varhigher("qcheck",vs[4]),free=c[1]+c[2]*X+c[4]*X^2,linear=c[3]+c[5]*X);
  my(prodF=free^2-free*linear*(E.a1*X+E.a3)-linear^2*(X^3+E.a2*X^2+E.a4*X+E.a6));
  my(abscissas=prod(i=1,5,X-A[i][1]));if(prodF!=-abscissas,error("conjugate normalization"));
  my(wr=sum(i=1,5,R[i]*R[(i+3)%5+1]^2),cr=apply(v->subst(Polrev(v,'x),'x,wr),co));
  my(neg=[-c[1]+E.a3*c[3],-c[2]+E.a1*c[3]+E.a3*c[5],c[3],-c[4]+E.a1*c[5],c[5]]);
  if(cr!=neg,error("first reversal of F"));
  my(rev=getco(wr));if(B*rev!=coordsInTower(wr,dims,vs)~,error("reversal coordinates"));
  [pc,apply(packVector,co),vector(6,i,packVector(getco(polcoef(abscissas,i-1,X)))),packVector(rev)]
};
makeDen(g,cc,h,tc)={
  my(w=Mod('z,Polrev(g,'z)),u=Mod('y,Polrev(h,'y)*w^0),v=Mod('x,divrem(Polrev(h,'x)*u^0,'x-u,'x)[1]));
  my(F=apply(k->subst(Polrev(k[2],'z),'z,w)/k[1],cc),T=diffPoint(tc,u,v));
  if(!ellisoncurve(E196(),T),error("second ordered difference"));
  my(ft=F[1]+F[2]*T[1]+F[3]*T[2]+F[4]*T[1]^2+F[5]*T[1]*T[2],out=packVector(coordsInTower(ft,[24,5,4],['z,'y,'x])));
  my(back=sum(i=0,3,sum(j=0,4,sum(k=0,23,out[2][1+k+24*j+120*i]*w^k*u^j*v^i)))/out[1]);
  if(ft==0||ft!=back,error("denominator export"));out
};
inverseDen(g,h,den)={
  my(w=Mod('z,Polrev(g,'z)),u=Mod('y,Polrev(h,'y)*w^0),v=Mod('x,divrem(Polrev(h,'x)*u^0,'x-u,'x)[1]));
  my(unpack=q->sum(i=0,3,sum(j=0,4,sum(k=0,23,q[2][1+k+24*j+120*i]*w^k*u^j*v^i)))/q[1]);
  my(ft=unpack(den),n=1/ft,out=packVector(coordsInTower(n,[24,5,4],['z,'y,'x])));
  if(unpack(out)*ft!=1,error("inverse export"));out
};
controlTower(co,w,u,v)=sum(i=0,3,sum(j=0,4,sum(k=0,23,co[2][1+k+24*j+120*i]*w^k*u^j*v^i)))/co[1];
controls196(fc,ac,g,cc,h,tc,den,inv)={
  my(out=List(),excluded=den[1]*prod(i=1,5,cc[i][1])*prod(i=1,2,ac[i][1]*tc[i][1]));
  if(#inv,excluded*=inv[1]);
  forprime(p=7,3000000,
    if(excluded%p==0||196794%p==0,next);
    my(R=polrootsmod(Polrev(fc),p));if(#R!=5,next);
    my(H=polrootsmod(Polrev(h),p));if(#H!=5,next);
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),u=H[1],v=H[2],F=apply(r->subst(Polrev(r[2]),x,w)/r[1],cc));
    if(subst(Polrev(g),x,w)!=0,error("wrong first fixed-field reduction"));
    my(E=ellinit([1,-1,0,-672055191,-6705708066275],p),A=vector(5,i,diffPoint(ac,R[i],R[i%5+1])),T=diffPoint(tc,u,v));
    my(B=diffPoint(tc,v,u));if(!ellisoncurve(E,T)||B!=ellneg(E,T),error("second difference reversal"));
    my(samples=List());for(x0=1,300,my(yy=ellordinate(E,x0));if(#yy,listput(samples,[Mod(x0,p),yy[1]]);if(#samples==12,break)));
    my(vals=List(),c=1/controlTower(den,w,u,v));if(#inv&&c!=controlTower(inv,w,u,v),error("reciprocal expansion"));
    foreach([T,samples[1]],U,
      my(ft=F[1]+F[2]*U[1]+F[3]*U[2]+F[4]*U[1]^2+F[5]*U[1]*U[2],zs=List());
      if(!ft,next);
      foreach(samples,Z,my(o=chordProduct(E,A,U,Z));if(!#o,next);
        if(o[1]*ft!=1||(U==T&&o[1]!=c),error("direct reciprocal chord product"));
        listput(zs,[lift(Z),lift(o[1])]);if(#zs==2,break));
      if(#zs==2,listput(vals,[lift(U),lift(ft),Vec(zs)]))
    );
    if(#vals==2,listput(out,[p,Vec(lift(R)),lift(w),Vec(lift(H)),lift(T),lift(c),Vec(vals)]));if(#out==3,break)
  );
  if(#out!=3,error("too few split control primes"));Vec(out)
};
fifth196(fc,ac,g,cc,h,tc,den)={
  my(out=List(),excluded=den[1]*prod(i=1,5,cc[i][1])*prod(i=1,2,ac[i][1]*tc[i][1]));
  forprime(p=11,20000000,
    if(p%5!=1||excluded%p==0||196794%p==0,next);
    my(R=polrootsmod(Polrev(fc),p));if(#R!=5,next);
    my(H=polrootsmod(Polrev(h),p));if(#H!=5,next);
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),u=H[1],v=H[2],c=1/controlTower(den,w,u,v),d=c^((p-1)/5));
    my(T=diffPoint(tc,u,v),A=vector(5,i,diffPoint(ac,R[i],R[i%5+1])));
    my(bar=1/controlTower(den,w,v,u),n=prod(i=1,5,1/(A[i][1]-T[1])));
    if(c*bar!=n,error("norm of unsigned product at prime"));listput(out,[p,lift(w),lift(u),lift(v),lift(c),lift(bar),lift(d),lift(n)]);
    if(sum(i=1,#out,out[i][7]!=1)>=2,break)
  );if(sum(i=1,#out,out[i][7]!=1)<2,error("two non-fifth-powers required"));Vec(out)
};
fixedBasis(a,e,deg,dims,vs)={
  my(B=matrix(2*deg,2*deg),v=1);
  for(i=1,deg,B[,i]=coordsInTower(v,dims,vs)~;B[,i+deg]=coordsInTower(e*v,dims,vs)~;v*=a);
  if(matrank(B)!=2*deg,error("fixed generator too small"));my(Bi=B^-1);
  my(fc=Bi*coordsInTower(v,dims,vs)~,dd=Bi*coordsInTower(e^2,dims,vs)~);
  if(fc[deg+1..2*deg]!=vector(deg)~||dd[deg+1..2*deg]!=vector(deg)~,error("expected fixed coefficients"));
  [Bi,concat(Vec(-fc[1..deg]),1),packVector(Vec(dd[1..deg]))]
};
diagonal(g,rev,h,inv)={
  my(w=Mod('z,Polrev(g,'z)),rr=subst(Polrev(rev[2],'z),'z,w)/rev[1]);
  if(subst(Polrev(g,'z),'z,rr)!=0||subst(Polrev(rev[2],'z),'z,rr)/rev[1]!=w,error("reversal field embedding"));
  my(A=w+rr,e=w-rr,U=Mod('y,Polrev(h,'y)),V=Mod('x,divrem(Polrev(h,'x)*U^0,'x-U,'x)[1]),S=U+V,D=V-U);
  my(ca=fixedBasis(A,e,12,[24],['z]),cs=fixedBasis(S,D,10,[5,4],['y,'x]));
  my(M=matrix(24,20,k,j,inv[2][k+24*(j-1)]/inv[1]));
  my(mult=matrix(20,20),D5=1/D^5);for(j=1,20,mult[,j]=coordsInTower(D5*U^((j-1)%5)*V^((j-1)\5),[5,4],['y,'x])~);
  my(orig=M*mult~,out=ca[1]*orig*cs[1]~,vals=vector(240));
  for(i=1,24,for(j=1,20,if((i<=12)!=(j<=10),if(out[i,j],error("anti-invariant mixed coefficient")),vals[((j-1)%10)*12+((i-1)%12)+1+if(i>12,120,0)]=out[i,j])));
  my(q=packVector(vals),BM=matrix(24,20,i,j,if((i<=12)!=(j<=10),0,q[2][((j-1)%10)*12+((i-1)%12)+1+if(i>12,120,0)]/q[1])));
  if(ca[1]^-1*BM*(cs[1]^-1)~!=orig||orig*(mult^-1)~!=M,error("fixed target reconstruction"));
  [ca[2],cs[2],ca[3],cs[3],q]
};
diagonalControl(a12,s10,e2,d2,target,list)={
  my(out=List());
  foreach(list,row,my(p=row[1],R=Mod(1,p)*row[2],w=Mod(row[3],p),S=Mod(1,p)*row[4],delta=S[2]-S[1],wr=sum(i=1,5,R[i]*R[(i+3)%5+1]^2));
    my(t=w+wr,z=S[1]+S[2],A=w-wr,eta=A*delta,c=Mod(row[6],p));
    if(subst(Polrev(a12),x,t)||subst(Polrev(s10),x,z),error("trace specialization"));
    if(subst(Polrev(e2[2]),x,t)/e2[1]!=A^2||subst(Polrev(d2[2]),x,z)/d2[1]!=delta^2,error("quadratic specialization"));
    my(val=sum(i=0,1,sum(j=0,9,sum(k=0,11,target[2][1+k+12*j+120*i]*t^k*z^j*eta^i)))/target[1]);
    if(val*delta^5!=c,error("diagonal control failed"));
    listput(out,[p,lift(t),lift(z),lift(eta),lift(delta),lift(val),lift(c)])
  );Vec(out)
};
