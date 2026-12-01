test()={
 my(E=ellinit(modelE),F=ellinit(modelF),n=#points,rows=apply(forms,data));
 my(reps=select(c->cmp(c,apply(v->(-v)%5,c))<0,vector(5^n,j,digits(5^n+j-1,5)[2..n+1])));
 my(cand=vector(#rows,i,reps));
 for(i=1,#places,
   my(p=places[i],A=ellinit(modelF,p),orderE=p+1-ellap(E,p),orderF=ellcard(A));
   if((p-1)%5 || orderE%5 || orderF%5,error("invalid support"));
   my(geom=libraryweight(F,5,p),rd=apply(R->elllog(A,ellmul(A,R,orderF/5),geom[5],5),points));
   my(out=vector(#rows));
   for(s=1,#rows,
     my(info=weightOnQuintic(rows[s],p,orderE));out[s]=info[1];
     cand[s]=select(v->(2*geom[7]*(rd*v~)^2)%5==out[s],cand[s]);
     if(!#cand[s],error(Str("candidate contradiction, model ",s,", p=",p,", weight=",out[s],", row=",rd,", b=",geom[7]))));
   print("p ",p," partner row ",rd," weight ",geom[7]," target forms ",out," candidate counts ",apply(v->#v,cand)));
 print("candidates ",cand);
 print("PASS");
};
iferr(test(),err,print(err);quit(1));
quit;
