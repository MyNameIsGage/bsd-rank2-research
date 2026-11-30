\\ Schaefer--Stoll full 3-descent for 53295337.a1, public curve only.
default(parisizemax,"2G");
default(realprecision,150);
a=1501; b=2078;
f=y^8-4*y^7+7*y^6-7*y^5+1693*y^4-3379*y^3+6040*y^2-4351*y-236639;
bn=bnfinit(f,1); kn=bn.nf; U=Mod(y,f); w=2*U-1; xx=w^2/3; yy=(3*xx^2+a)/(2*w);
if(yy^2!=xx^3+a*xx+b || (3*xx^2+a)^2!=12*xx*yy^2,error("torsion algebra"));
conjug(v)=subst(lift(v),y,1-U);
anti(v)=v/conjug(v);
prime3=idealprimedec(kn,3); if(#prime3!=1 || prime3[1].e!=8,error("prime at three"));
Pval=24-yy-w*(-1-xx); Qval=280-yy-w*(31-xx);
print("field class invariant factors ",bn.cyc,"; signature ",kn.sign,"; unique prime at 3 with e=",prime3[1].e);
print("P,Q locally cubes at 3? ",[nfislocalpower(kn,prime3[1],Pval,3),nfislocalpower(kn,prime3[1],Qval,3)]);
localgen=if(!nfislocalpower(kn,prime3[1],Pval,3),Pval,Qval); if(nfislocalpower(kn,prime3[1],localgen,3),error("need another local point"));
unitgens=bn.fu;
classgens=vector(#bn.gen,i,nfbasistoalg(kn,bnfisprincipal(bn,idealpow(kn,bn.gen[i],3),3)[2]));
for(i=1,#classgens,if(idealhnf(kn,classgens[i])!=idealpow(kn,bn.gen[i],3),error("ideal certificate")));
candidates=apply(anti,concat(unitgens,classgens));
\\ B parametrizes affine lines on the eight nonzero 3-torsion points, slope m=z/3.
fb=z^8+162*a*z^4-2916*b*z^2-2187*a^2; kb=nfinit(fb); m=Mod(z,fb)/3; intercept=-(m^4+a)/(2*m);
xpoly=x^3-m^2*x^2+(m^4+2*a)*x-a^2/(3*m^2);
xd=Mod(x,xpoly); yd=m*xd+intercept; ud=(1+(3*xd^2+a)/(2*yd))/2;
if(yd^2!=xd^3+a*xd+b || subst(f,y,ud)!=0,error("affine line incidence"));
lineimage(v)=norm(subst(lift(v),y,ud));
for(i=1,#candidates,vi=candidates[i]; nrm=lineimage(vi); iscube=nfeltispower(kb,nrm,3,&croot); if(iscube && nfbasistoalg(kb,croot)^3!=nrm,error("cube root")); print("candidate ",i," norm to plus ",lift(conjug(vi)*vi)," affine-line cube ",iscube," local logs ",select(j->nfislocalpower(kn,prime3[1],vi/localgen^j,3),[0,1,2])););
for(i=1,#candidates,print("ALPHA ",i," ",Vecrev(lift(candidates[i]),8)));
print("PVAL ",Vecrev(lift(Pval),8)); print("QVAL ",Vecrev(lift(Qval),8));
quit
