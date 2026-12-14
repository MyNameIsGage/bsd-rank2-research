read("audit.gp");
L4 = [["433a1",[1,0,0,0,1],5], ["446d1",[1,-1,0,-4,4],5], ["563a1",[1,1,1,-15,16],5], ["5077a1",[0,0,1,-7,6],5]];
print("label,p,m,r,tam,vR,vK,v(c6),split,v(kapOwn-kapPari),Hm=-zz,G0-Gc~zz,v(Rc-Rpari)-vR,c,Ae1=cw,Kunit,Runit,kap/d mod25,2c6/5 mod25,e* mod p^3");
for(i = 1, #L4, my(t = getabstime()); print(audit(L4[i][1], L4[i][2], L4[i][3]), "  ", (getabstime()-t), "ms"));
