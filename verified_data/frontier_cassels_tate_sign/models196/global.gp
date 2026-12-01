globalRows()={
  my(E=ellinit(modelE));
  for(i=1,#data,my(Q=forms(data[i]),field=fieldPoint(Q),chart=pointedChart(Q,field[3]));
    if(!#chart,error("unexpected quintic flex"));
    my(image=mappedResidual(data[i],Q,chart,E));
    print("model ",i+offset," hyperplane ",field[1]," monic field polynomial ",field[2]," c4/c6 and residual point checked"));
};
setrand(seed);iferr(globalRows();print("PASS"),err,print(err);quit(1));quit;
