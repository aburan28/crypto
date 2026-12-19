setrand(1);
data(j,d)={my(E=if(j==1,ellinit([-d^2,0]),ellinit([0,d,0,-2*d^2,0])),v=ellrank(E));return([v[2]+v[3],v[2]])};
{
  for(k=1,4,
    my(j=if(k==2,2,1), p=if(k<3,3,if(k==3,73,2)), q=[937,577,1097,73][k]);
    my(seeds=if(k<4,[1,-1,2,-2,p,-p,2*p,-2*p],[1,-1,2,-2]));
    for(i=1,#seeds,
      my(d=seeds[i],s=data(j,d),t=data(j,d*q));
      if(t!=s+[2,0],quit(1));
      if(k<3,
        my(c=data(j,d*2593));
        if(c!=s+[2,2],quit(1));
        print(j," ",d," ",q," ",s," -> ",t," control ",c),
        print(j," ",d," ",q," ",s," -> ",t)
      )
    )
  );
  if(data(1,1321)!=[2,2] || data(1,2*1321)!=[2,0],quit(1));
  print("28 preservation, 16 growth and 2 single-bit checks passed")
}
