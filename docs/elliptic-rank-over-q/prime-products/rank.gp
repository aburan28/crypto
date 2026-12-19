P=[17,1361,3617,3707633];
setrand(1);
{
  for(m=1,15,
    my(n=prod(i=1,4,if(bittest(m,i-1),P[i],1)));
    my(r=ellrank(ellinit([-n^2,0])));
    print(n, " rank interval [",r[1],",",r[2],"]");
    if(r[1]!=0 || r[2]!=0, quit(1))
  );
  print("15 rank intervals checked");
}
