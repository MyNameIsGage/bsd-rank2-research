minors(a,b,c,d)={
  my(A=-a+b,B=1-d,C=a-2*d,D=a-c-d,H=-1+a+b+2*d,I=-a+c+d,J=-1-a,K=-1+a+c,L=b+c);
  [A-C*J+D*I,B-C*L+D*K,H-I*L+J*K,A*L-B*J+D*H,A*K-B*I+C*H]
};
bFrom(a,c,d)=a-(a-2*d)*(1+a)+(a-c-d)^2;
plane(a,c,d)=minors(a,bFrom(a,c,d),c,d)[2..3];
eliminant(a)={my(pair=plane(a,'x,'y));polresultant(pair[1],pair[2],'x)};
