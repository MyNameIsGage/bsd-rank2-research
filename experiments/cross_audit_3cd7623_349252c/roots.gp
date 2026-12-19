read("ray.gp");
roots(d,p)={
  my(K=bnfinit(y^2-y+(1+d)/4),V=idealprimedec(K,p),i=if(idealval(K,y-root(d,p),V[1]),1,2));
  my(B=bnrinit(K,idealpow(K,V[i],2),1),u=bnrisprincipal(B,1+p,0)[1],c=[B.cyc[1]/p*(1/u%p)]);
  my(h=p*chareval(B,c,V[3-i]),e=p*chareval(B,c,2*y-1),Z=exp(2*Pi*I/p^2),z=Z^p);
  if(p*chareval(B,c,1+p)!=1 || 2*e%p!=raylog(d,p),error("character"));
  print("d,p,ray_group,chi,conductor_norm,exponents_571_Pbar_different=", [d,p,B.cyc,c,idealnorm(K,bnrconductor(B,c)[1]),p*chareval(B,c,571),h,e]);
  for(k=1,p-1,
    my(t=sum(a=1,p^2,if(a%p,z^(k*raylog(a,p))*Z^a)),W=bnrrootnumber(B,k*c%B.cyc[1]),b=z^(k*(e-2*h))*t/p);
    print("k,Artin,local_diff,global=", [k,W,abs(W-b),-z^(k*raylog(571,p))*W^2]);
    if(abs(W-b)>10^-27,error("root"))
  )
}
roots(3,7);
roots(19,5);
