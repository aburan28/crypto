check(ok,msg)=if(!ok,error(msg))
{
for(i=1,4,
  t=[2,3,8,9][i];
  E=ellinit([3*t,0,t^3-1,0,0]);
  r=[0,0,1,1][i];
  check(ellrank(E)[1..2]==[r,r] && elltors(E)[1]==3,"rank interval or torsion");
  h=factor(elldivpol(E,3))[,1];
  check(#h==3 && poldegree(h[1])==1 && poldegree(h[2])==1,"two invariant lines");
  red=ellglobalred(E); a=1;
  for(j=1,matsize(red[4])[1],
    q=red[4][j,1];
    if(q!=3 && red[5][j][4]%3==0,a*=q)
  );
  check(a==[7,26,511,182][i],"component support");
  f=polredbest(polcompositum(x^2+x+1,x^3-a)[1]);
  check(poldegree(f)==6,"row compositum degree");
  b=bnfinit(f,1);
  check(bnfcertify(b)==1,"class certificate");
  d=#select(n->n%3==0,b.cyc);
  check(d==[1,1,4,5][i] && r<=d+2,"class dimension");
  print("t=",t,", rank ",r,", radical ",a,", certified invariants ",b.cyc)
)
}
{
q=13;
B=lift(chinese([Mod(2+q^3,q^4),Mod(1,5),Mod(0,7),Mod(13,121)]));
E=ellinit([0,0,0,-3,B]);
check(ellcard(E,5)%2 && ellap(E,7)==0 && valuation(E.disc,11)==1,"global images");
check(elllocalred(E,q)[4]==3 && ellap(E,q)==1 && valuation(E.disc,q)==3,"split I3");
check(lift(Mod(E.disc/q^3/144^3-(-1/12)^3,q))==0,"leading unit");
check(ispower(E.disc/q^3/144^3+O(13),3),"local cube");
D=ellinit([0,0,0,-27,-27*B]);
f=polresultant(elldivpol(D,3,y), x^2-y^3+27*y+27*B,y);
check(poldegree(f)==8 && polisirreducible(f),"degree eight");
print("B=",B,", split I3 at 13, irreducible degree-eight row polynomial")
}
{
g=factorpadic(f,13,15)[,1];
check(vector(#g,j,poldegree(g[j]))==vector(8,j,1),"split rows");
C=2+2*13^3;
D=ellinit([0,0,0,-27,-27*C]);
f=polresultant(elldivpol(D,3,y), x^2-y^3+27*y+27*C,y);
g=factorpadic(f,13,15)[,1];
check(vecsort(vector(#g,j,poldegree(g[j])))==[1,1,3,3],"corrupt unit");
print("eight linear factors, changed unit gives degrees 1 1 3 3")
}
