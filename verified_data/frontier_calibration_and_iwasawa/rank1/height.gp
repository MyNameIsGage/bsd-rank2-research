E=ellinit([1,-1,0,-672055191,-6705708066275]);P=[-14967,7490];
for(i=1,2,k=[7,10][i];r=ellpadicregulator(E,5,k,[P])/log(6+O(5^(k+2)));print("regulator ",[k,valuation(r,5),lift(r+O(5^5))]));
print("PASS");quit;
