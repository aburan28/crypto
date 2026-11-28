\\ Independent codomain-only replay of the fixed public subgroup receipt.
p=1019;r=17;E2=ellinit([Mod(1015,p),Mod(0,p)]);
H=[Mod(434,p),Mod(155,p)];
expected=[434,255,987,662,89,278,324,541,541,324,278,89,662,987,255,434];
if(ellcard(E2)!=1020 || !ellisoncurve(E2,H) || ellorder(E2,H)!=r,error("codomain anchors"));
replay()={my(xs=vector(r-1),n=0,equal=0,fail=0,first=0,s,lhs,rhs);
  for(k=1,r-1,xs[k]=lift(ellmul(E2,H,k)[1]));
  if(xs!=expected,error("producer table mismatch"));
  for(a=1,r-1,for(b=1,r-1,
    s=(a+b)%r;if(s!=0,
      n++;lhs=xs[s];rhs=(xs[a]*xs[b])%p;
      if(lhs==rhs,equal++,fail++;if(first==0,first=[a,b,lhs,rhs]));
    );
  ));
  if(n!=240 || fail!=240 || equal!=0 || first!=[1,1,255,860],error("product replay mismatch"));
  print("replay_order=",r," point_anchors=16 pair_count=",n," equalities=",equal,
    " failures=",fail," first_failure=",first);
};
replay();print("complete codomain-only item16 replay");
