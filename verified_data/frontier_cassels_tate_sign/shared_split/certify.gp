run()={
 my(h=x^5-4*x^3-8*x^2+4*x-4,l=x^3-x^2-14*x+34,cf=polredbest(polcompositum(h,l)[1]),B=bnfinit(cf,1),K=bnfinit(h,1));
 my(P=[2,13,109],SL=concat(apply(p->idealprimedec(B,p),P)),SK=concat(apply(p->idealprimedec(K,p),P)));
 print("2-S-class group orders [K,L] ",[bnfsunit(K,SK)[5][1],bnfsunit(B,SL)[5][1]]);
 for(i=1,3,print("p ",P[i]," K [e,f] ",apply(u->[u.e,u.f],idealprimedec(K,P[i]))," L [e,f] ",apply(u->[u.e,u.f],idealprimedec(B,P[i]))));
 print("unconditional full BNF certifications K,L ",bnfcertify(K)," ",bnfcertify(B));
 print("PASS")
};
run();
quit;
