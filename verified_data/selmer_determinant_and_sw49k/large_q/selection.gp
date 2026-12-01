selectprimes()={
  my(E=ellinit([0,1,1,-2,0]),p=48889,a,ord);
  while(1,p=nextprime(p+1);a=ellap(E,p);ord=(389%p!=0 && a%p!=0);
    print("prime ",[p,a,ord]);if(p>49000 && ord,break));
};
iferr(selectprimes(),e,print(e);quit(1));quit
