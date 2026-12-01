\\ Certify the invariant differential in characteristic zero using a degree-five closed point.
fieldPoint(Q) = {
  for(n=0,if(#fixedH,0,16),my(h=if(#fixedH,fixedH,if(n==0,[0,0,0,0,1],vector(5,i,random(5)-2))),sec);
    if(h==vector(5),next);
    iferr(sec=section(Q,h),err,next);
    my(A=sec[1],M=sec[3],G=sum(i=1,4,i*M[i]),f=charpoly(G,'z));
    if(!polisirreducible(f),next);
    my(a=Mod('z,f),w=matker(G-a*matid(5))[,1],k=1);
    while(!w[k],k++);
    my(P=A*vector(4,i,(M[i]*w)[k]/w[k])~);
    if(!isOn(Q,P) || h*P,error("closed point"));
    return([h,f,P]));
  error("no irreducible section in bound");
};
