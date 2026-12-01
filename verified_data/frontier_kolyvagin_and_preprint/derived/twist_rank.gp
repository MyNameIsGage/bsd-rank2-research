E = ellinit([0,1,1,-2,0]); ED=ellinit(elltwist(E,-67));
print("rank, effort 0: ",ellrank(ED));
print("rank, effort 2: ",ellrank(ED,2));
u=ellheegner(ED);
if(!ellisoncurve(ED,u) || u==[0],error("point reconstruction"));
print("Heegner point: ",u);
print("saturated: ",ellsaturation(ED,[u],100));
