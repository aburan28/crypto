setrand(1);
{
  for(i=1,2,
    my(d=[41,113][i], v=ellrank(ellinit([-d^2,0])));
    if([v[1],v[2],v[3]]!=[[2,2,0],[0,2,0]][i],quit(1));
    print(d," rank interval ",[v[1],v[2]]," pure dimensions ",[v[2]+v[3],v[2]])
  )
}
