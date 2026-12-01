/* Calibrate Sha_an pipeline: Sha = L^(r)(1)/r! / (ellbsd(E)*Reg), Reg from ellrank points saturated to 100 */
default(parisize,10^9); default(parisizemax,4*10^9); default(realprecision,38);
shaan(a)={my(E=ellinit(a),M=ellminimalmodel(E),ar,r,g,R,t);
  E=M; ar=ellanalyticrank(E); r=ar[1];
  if(r==0, R=1, g=ellrank(E); if(g[1]<r, return([r,"nogens",g[1..3]])); g=ellsaturation(E,g[4],100); R=matdet(ellheightmatrix(E,g)));
  [r, ar[2]/(r!)/(ellbsd(E)*R), ellglobalred(E)[1]]};
t=getabstime();
print("389a1 ", shaan([0,1,1,-2,0]));
print("53295337a1 ", shaan([1,-1,0,94,9]));
print("194040cu1 ", shaan([0,0,0,-456382227,-3752677112114]));
print("2834d1 ", shaan([1,-1,1,-8109,-279017]));
print("196794cd1 ", shaan([1,-1,0,-672055191,-6705708066275]));
print("1141a1 ", shaan([1,0,0,-27,94]));
print("66b3 ", shaan([1,1,1,-352,-2689]));
print("ms ",getabstime()-t);
