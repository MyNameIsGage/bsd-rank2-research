\\ Search for transverse rational rows in the exact single-q layer.
search(A,P,Q,q,limit)={
  my(E=ellinit(A),record=List(),omega=0);
  forprimestep(l=1+2*q,1+2*q*limit,2*q,
    if(E.disc%l && (l-1)%(q*q),
      my(n=l+1-ellap(E,l));
      if(n%q==0 && n%(q*q),
        my(D=ellinit(A,l),U=ellmul(D,P,n/q),V=ellmul(D,Q,n/q),v);
        if(U!=[0] || V!=[0],
          v=if(U==[0],[0,1],[1,if(V==[0],0,elllog(D,V,U,q))]);
          if(!#record || v!=record[1][3],
            listput(record,[l,n,v]);
            if(#record==2,break))
        )
      )
    )
  );
  if(#record==2,omega=matdet(matrix(2,2,i,j,record[i][3][j]))%q);
  print("q",q," ",[limit,Vec(record),omega])
};
runall()={
  search([1,-1,0,94,9],[0,3],[8,31],3,100);
  foreach([37,41,1009,49003],q,search([0,1,1,-2,0],[0,0],[1,0],q,2400000));
  print("PASS")
};
iferr(runall(),e,print(e);quit(1));quit(0)
