setrand(1);
levels(a)={my(r=ellrank(ellinit(a)));return([r[2]+r[3],r[2]])};
{
for(j=1,2,
  n=[17,113][j];L=ellisomat(ellinit([-n^2,0]),0,1);
  s=apply(levels,L[1]);
  if(#s!=4||s[1]!=[2,2*j-2]||vecmin(apply(u->u[j],s))!=0,quit(1));
  for(i=1,4,if(s[i][1]<s[1][2]||s[1][1]<s[i][2],quit(1)));
  print(n," ",s)
)
}
