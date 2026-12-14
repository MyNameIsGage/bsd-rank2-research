\\ Exact local p-saturation witnesses for the Cremona points.
model=[1,-1,0,-79,289];
pts=[[6,-1],[4,3],[5,-2],[8,7]];
targets=[5,7,11,13,157,331];

witnesses(p) = {
  my(A=matrix(0,4),E,m,Q,T,v,J);
  forprime(q=3,50000,
    if(q==p || 234446%q==0,next);
    E=ellinit(model,q); m=ellcard(E);
    if(valuation(m,p)!=1,next);
    Q=vector(4,i,ellmul(E,Mod(pts[i],q),m/p)); T=[0];
    for(i=1,4,if(Q[i]!=[0],T=Q[i];break));
    if(T==[0],next);
    v=vector(4,i,if(Q[i]==[0],0,elllog(E,Q[i],T,p)));
    J=if(#A==0 || matsize(A)[1]==0,Mat(v),matconcat([A;Mat(v)]));
    if(matrank(Mod(J,p))!=matsize(J)[1],next);
    A=J;
    for(i=1,4,if(ellmul(E,T,v[i])!=Q[i],error("discrete log witness")));
    print(strjoin(apply(t->Str(t),concat([[p,q,m],lift(T),v])),","));
    if(matsize(A)[1]==4,return()));
  error("insufficient reduction rank");
};

print("p,q,card,Tx,Ty,d1,d2,d3,d4");
iferr(foreach(targets,p,witnesses(p)),err,print("FAILED ",err);quit(1));
print("DONE");
quit;
