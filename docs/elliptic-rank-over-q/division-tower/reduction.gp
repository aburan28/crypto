check(ok,msg)=if(!ok,error(msg))
{
p=23;
for(i=1,3,
  B=[0,1,25][i]; E=ellinit([-3,B]);
  ap=ellap(E,p); red=elllocalred(E,p);
  check(ap==[0,1,1][i] && red[1]==[0,0,1][i],"reduction type");
  if(i<3,
    H=polcoef((Mod(1,p)*(x^3-3*x+B))^((p-1)/2),p-1);
    check(H==Mod(ap,p),"Hasse invariant");
    check(ellcard(E,p)==p+1-ap,"point count");
    check((H==0)==(i==1),"swapped ordinary and supersingular"),
    check(red[2]==5 && valuation(E.j,p)==-1,"Tate valuation");
    check(ellap(elltwist(E,quaddisc(5)),p)==-1,"nonsplit control"));
  print("B=",B," conductor exponent ",red[1]," trace ",ap));
print("reduction controls passed")
}
