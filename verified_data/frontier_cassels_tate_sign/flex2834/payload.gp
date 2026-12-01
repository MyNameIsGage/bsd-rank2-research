\\ Parse only polynomial data emitted in universal.txt by universal.gp.
polyAfter(s,prefix)={my(v=Vecsmall(s),n=#Vecsmall(prefix));if(Strchr(v[1..n])!=prefix,error("receipt changed"));eval(Strchr(v[n+1..#v]))};
payload()={
  my(v=readstr("universal.txt"),f=polyAfter(v[2],"minimal polynomial "),a=Mod('z,f));
  my(pts=[1,a,Mod(polyAfter(v[4],"x3 = "),f),Mod(polyAfter(v[5],"x4 = "),f),Mod(polyAfter(v[6],"x5 = "),f)]);
  my(h=vector(5,i,Mod(polyAfter(v[6+i],Str("hyperplane coefficient ",i," = ")),f)));
  [f,pts,h]
};
