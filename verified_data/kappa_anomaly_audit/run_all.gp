read("audit.gp"); read("all_pairs.gp");
print("label,N,p,m,r,tam,vR,vK,v(c6),split,v(kapOwn-kapPari),Hm=-zz,G0-Gc~zz,v(Rc-Rpari)-vR,c,Ae1=cw,Kunit,Runit,kap/d mod25,2c6/5 mod25,e* mod p^3");
for(i = 1, #ALL, iferr(print(audit(ALL[i][1], ALL[i][2], ALL[i][3])), e, print(ALL[i][1], " ", ALL[i][3], " ERROR ", e)));
